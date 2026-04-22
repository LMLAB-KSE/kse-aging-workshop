#### Script header and instructions ####

# Differential expression analysis with DESeq2

# Replace all occurrences of "your_code_here" with your code.

# Refer to the DESeq2 vignette for additional information and help

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(DESeq2)
library(apeglm)
library(data.table)
library(ComplexUpset)
library(ggplot2)
library(ggrepel)

#### Load DESeq2 object from task 4 ####

dds_senescence <- readRDS(file = "data/task4/dds_senescence.rds")

#### Refactor levels and fit the GLM ####

# We already defined a design formula based on irradiation time and batch.
# Since `irr_info` is categorical, set the reference level
# to the control group ("Proliferating").
dds_senescence$irr_info <- relevel(
  dds_senescence$irr_info,
  ref = "Proliferating"
)

# Fit the DESeq2 GLM.
dds_senescence <- DESeq(dds_senescence)

# After fitting, inspect the dispersion plot as a diagnostic.
# Dispersion estimates follow the negative binomial mean-variance model.
plotDispEsts(dds_senescence)

#### Call differentially expressed genes ####

# DESeq2 estimates beta coefficients for each explanatory variable.
# Since the design already accounts for batch, we can now request contrasts
# between groups of interest. Here, irradiation time is categorical, so we
# compare each post-IR state against the proliferating state.
# This produces 3 tests, which we process into one row-bound `data.table`.
deg_irr_vs_proliferation <- rbindlist(
  lapply(
    list(
      irr4 = "Post_IR_4",
      irr10 = "Post_IR_10",
      irr20 = "Post_IR_20"
    ),
    function(irr_time) {
      deg <- results(
        dds_senescence,
        contrast = c("irr_info", irr_time, "Proliferating"),
        alpha = 0.05
      )
      deg <- lfcShrink(
        dds_senescence,
        coef = paste0("irr_info_", irr_time, "_vs_Proliferating"),
        res  = deg,
        type = "apeglm"
      )
      deg$regulation <- ifelse(
        deg$padj <= 0.05 & deg$log2FoldChange >= log2(1.5),
        "UP",
        ifelse(
          deg$padj <= 0.05 & deg$log2FoldChange <= -log2(1.5),
          "DOWN",
          "NS"
        )
      )
      deg$irr_info <- irr_time
      deg <- as.data.table(
        deg,
        keep.rownames = "gene_id"
      )
      deg[
        as.data.table(rowRanges(dds_senescence)),
        gene_name := i.gene_name,
        on = "gene_id"
      ]
    }
  )
)

# This DEG table has three times the number of tested genes
# because it combines three contrasts. Use column `irr_info`
# to identify the corresponding contrast.

#### Display number of DEGs per time point ####

# Display how DEGs are distributed across the three time points.
# For example, count genes upregulated at both day 10 and day 20
# relative to proliferation. An UpSet plot is useful for this,
# after reshaping the data table.

# Create the UpSet plot for upregulated genes.
upset(
  dcast(
    unique(
      deg_irr_vs_proliferation[regulation == "UP", .(gene_id, irr_info)]
    ),
    gene_id ~ irr_info,
    fun.aggregate = length,
    value.var = "irr_info"
  ),
  intersect = unique(deg_irr_vs_proliferation$irr_info),
  name = "UP genes",
  width_ratio = 0.2
)

# Create the UpSet plot for downregulated genes.
upset(
  dcast(
    unique(
      deg_irr_vs_proliferation[regulation == "DOWN", .(gene_id, irr_info)]
    ),
    gene_id ~ irr_info,
    fun.aggregate = length,
    value.var = "irr_info"
  ),
  intersect = unique(deg_irr_vs_proliferation$irr_info),
  name = "UP genes",
  width_ratio = 0.2
)

#### Volcano plots ####

# Volcano plots provide an overview of DEG significance and effect size.

# Define a function that creates a volcano plot for one contrast.
make_volcano_plot <- function(
    dt,
    top_genes,
    lfc_thr = log2(1.5),
    fdr_thr = 0.05
) {
  regulation_cols <- c(
    "DOWN" = "royalblue3",
    "NS" = "grey80",
    "UP"   = "firebrick3"
  )
  ggplot(
      dt,
      aes(
        x = log2FoldChange,
        y = -log10(padj),
        colour = regulation
      )
    ) +
    geom_point(alpha = 0.8, size = 1) +
    geom_vline(xintercept = c(-lfc_thr, lfc_thr),
      linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(fdr_thr),
                linetype = "dashed", linewidth = 0.4) +
    scale_color_manual(values = regulation_cols, name = "Change") +
    labs(
      x = "log2 fold change",
      y = "-log10(FDR)"
    ) + 
    geom_text_repel(
      data = top_genes,
      aes(label = gene_name),
      size = 3,
      max.overlaps = 20,
      box.padding = 0.4,
      point.padding = 0.2,
      segment.size = 0.3
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

# Call it for the three contrasts of interest.
make_volcano_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_4"],
  top_genes = deg_irr_vs_proliferation[
    irr_info == "Post_IR_4"
  ][order(padj)][1:25]
)
make_volcano_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_10"],
  top_genes = deg_irr_vs_proliferation[
    irr_info == "Post_IR_10"
  ][order(padj)][1:25]
)
make_volcano_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_20"],
  top_genes = deg_irr_vs_proliferation[
    irr_info == "Post_IR_20"
  ][order(padj)][1:25]
)

#### MA plots ####

# MA plots are another standard DEG visualization.

# Define a custom MA plot function.
make_ma_plot <- function(
    dt,
    lfc_limit = 2,
    lfc_thr = log2(1.5)
  ) {
  dt <- copy(dt)
  dt[,
     status := fifelse(
       log2FoldChange >  lfc_limit, "high",
       fifelse(
         log2FoldChange < -lfc_limit, "low",
         "in"
       )
     )
  ]
  dt[, y_plot := pmax(pmin(log2FoldChange, lfc_limit), -lfc_limit)]
  change_cols <- c(
    "DOWN" = "royalblue3",
    "NONE" = "grey80",
    "UP"   = "firebrick3"
  )
  ggplot(dt, aes(x = baseMean)) +
    geom_point(
      data = dt[status == "in"],
      aes(y = y_plot, colour = regulation),
      alpha = 0.8, size = 1
    ) +
    geom_point(
      data = dt[status == "high"],
      aes(y = y_plot, colour = regulation),
      shape = 24, fill = "white",
      alpha = 0.9, size = 1.5, stroke = 0.4
    ) +
    geom_point(
      data = dt[status == "low"],
      aes(y = y_plot, colour = regulation),
      shape = 25, fill = "white",
      alpha = 0.9, size = 1.5, stroke = 0.4
    ) +
    geom_hline(yintercept = 0, linetype = "solid", linewidth = 0.4) +
    geom_hline(
      yintercept = c(-lfc_thr, lfc_thr),
      linetype = "dashed", linewidth = 0.4
    ) +
    scale_x_log10() +
    coord_cartesian(ylim = c(-lfc_limit, lfc_limit)) +
    scale_color_manual(values = change_cols, name = "Change") +
    labs(
      x = "Mean of normalized counts",
      y = "log2 fold change"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5),
      panel.grid.minor = element_blank(),
      legend.position = "none"
    )
}

# Call it for the three contrasts of interest.
make_ma_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_4"],
)
make_ma_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_10"],
)
make_ma_plot(
  deg_irr_vs_proliferation[irr_info == "Post_IR_20"],
)

#### Save DEG results ####

saveRDS(
  deg_irr_vs_proliferation,
  file = "data/task5/deg_irr_vs_proliferation.md"
)
