################################################################################
# INSTRUCTOR SCRIPT
# Cross-study senescence RNA-seq workshop
# Bioinformatics & Ageing Workshop
#
# This is the COMPLETE working script. Keep it for reference only.
# Students work from student_script.r.
#
# Dataset: 230 human RNA-seq samples from ~40 public studies,
# covering three cell states: Proliferating, Quiescence (CQ),
# and Cellular Senescence (CS), with six substates.
#
# Data files (in data/bulk):
#   senescence_counts.csv   – raw count matrix (genes x samples)
#   senescence_metadata.csv – sample metadata table
################################################################################

#### 0. Load libraries ####

library(DESeq2)       # differential expression
library(limma)        # removeBatchEffect for PCA visualisation
library(ggplot2)      # general plotting
library(ggrepel)      # label repelling in volcano plots
library(pheatmap)     # heatmaps
library(RColorBrewer) # colour palettes
library(data.table)   # fast data manipulation
library(ComplexUpset) # upset plots
library(ggvenn)       # Venn diagrams  (install.packages("ggvenn"))
library(clusterProfiler) # GO / KEGG enrichment
library(enrichplot)      # enrichment visualisation
library(org.Hs.eg.db)    # human gene annotation
library(msigdbr)         # MSigDB gene sets
library(biomaRt)         # Ensembl queries for homology
library(apeglm)          # LFC shrinkage

################################################################################
# SECTION 1 – Load the data
################################################################################

#### 1a. Read raw counts and metadata ####

counts_mat <- read.csv("data/bulk/senescence_counts.csv", row.names = 1, check.names = FALSE)
metadata   <- read.csv("data/bulk/senescence_metadata.csv", row.names = 1, check.names = FALSE)

# Make sure columns of counts match rows of metadata (same order).
stopifnot(identical(colnames(counts_mat), rownames(metadata)))

# Quick look at the data
dim(counts_mat)   # 14194 genes x 230 samples
head(metadata[, c("study", "cell_state", "cell_substate")])

# How many samples per cell substate?
table(metadata$cell_substate)

#### 1b. Build a DESeqDataSet ####

# Convert metadata columns used as factors
metadata$cell_substate <- gsub(" ", "_", metadata$cell_substate)
metadata$cell_substate <- gsub("-", "_", metadata$cell_substate)
metadata$cell_substate <- factor(
  metadata$cell_substate,
  levels = c("Proliferating",
             "Contact_inhibited_CQ", "Serum_starved_CQ",
             "Oncogene_induced_CS",  "Replicative_CS", "Stress_induced_CS")
)
metadata$study <- factor(metadata$study)

# Build DESeqDataSet. Design accounts for study batch + cell substate.
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData   = metadata,
  design    = ~ study + cell_substate
)

cat("DESeqDataSet built:", dim(dds), "genes x samples\n")

################################################################################
# SECTION 2 – Normalisation, PCA and batch correction
################################################################################

#### 2a. Filter lowly expressed genes ####

# Keep genes with at least 10 counts in the smallest group
smallest_group <- min(table(metadata$cell_substate))
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds  <- dds[keep, ]
cat("Genes after filtering:", nrow(dds), "\n")

#### 2b. VST normalisation (blind) ####

vsd <- vst(dds, blind = TRUE)

#### 2c. PCA BEFORE batch correction ####

# ntop = 500: PCA is computed on the 500 most variable genes (matching the
# paper's pca_rds(ntop=500) and DESeq2 plotPCA default).
# Colouring by study reveals the cross-study batch effect.
pca_raw <- plotPCA(vsd, intgroup = c("study", "cell_substate"),
                   ntop = 500, returnData = TRUE)
pct_var  <- round(100 * attr(pca_raw, "percentVar"))

p_before <- ggplot(pca_raw, aes(PC1, PC2, colour = cell_state, shape = cell_substate)) +
  geom_point(size = 2.5, alpha = 0.8) +
  xlab(paste0("PC1: ", pct_var[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var[2], "% variance")) +
  labs(title = "PCA – before batch correction") +
  theme_bw() +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))
print(p_before)

#### 2d. Batch-corrected VST via limma::removeBatchEffect ####

# IMPORTANT: the `design` argument protects the biological variable of interest
# (cell_substate) so that the correction removes only the study effect, not the
# senescence signal. This matches the paper's protect_col = 'cell_substate'
# argument passed to WGCNA::removeBatchEffect (which wraps limma internally).
protect_design <- model.matrix(~ cell_substate,
                               data = as.data.frame(colData(vsd)))

vsd_corrected <- vsd  # copy the VST object
assay(vsd_corrected) <- limma::removeBatchEffect(
  assay(vsd),
  batch  = vsd$study,
  design = protect_design
)

#### 2e. PCA AFTER batch correction ####

# Use abbreviated substate labels to match the paper's figure style:
#   OIS = Oncogene_induced_CS, SIPS = Stress_induced_CS, RS = Replicative_CS
#   CICQ = Contact_inhibited_CQ, SSCQ = Serum_starved_CQ
abbrev_labels <- c(
  "Proliferating"        = "Proliferating",
  "Contact_inhibited_CQ" = "CICQ",
  "Serum_starved_CQ"     = "SSCQ",
  "Oncogene_induced_CS"  = "OIS",
  "Replicative_CS"       = "RS",
  "Stress_induced_CS"    = "SIPS"
)

pca_corr <- plotPCA(vsd_corrected, intgroup = c("study", "cell_substate"),
                    ntop = 500, returnData = TRUE)
pct_var_c <- round(100 * attr(pca_corr, "percentVar"))

# Add abbreviated labels column for plotting
pca_corr$substate_label <- abbrev_labels[as.character(pca_corr$cell_substate)]
pca_corr$substate_label <- factor(pca_corr$substate_label,
                                   levels = abbrev_labels)

p_after <- ggplot(pca_corr, aes(PC1, PC2,
                                 colour = substate_label,
                                 shape  = substate_label)) +
  geom_point(size = 2.5, alpha = 0.8) +
  xlab(paste0("PC1: ", pct_var_c[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var_c[2], "% variance")) +
  labs(title  = "PCA – after study batch correction",
       colour = "Cell substate", shape = "Cell substate") +
  theme_bw()
print(p_after)

# Also show that batch correction worked: re-colour by study
p_after_study <- ggplot(pca_corr, aes(PC1, PC2, colour = study)) +
  geom_point(size = 2, alpha = 0.7) +
  xlab(paste0("PC1: ", pct_var_c[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var_c[2], "% variance")) +
  labs(title = "PCA after correction – coloured by study") +
  theme_bw() +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))
print(p_after_study)

################################################################################
# SECTION 3 – Hierarchical clustering of samples
################################################################################

# Compute Euclidean distances on batch-corrected VST values
sample_dists <- dist(t(assay(vsd_corrected)))

# Annotation colours for the heatmap
anno_df <- as.data.frame(colData(dds)[, c("cell_substate", "cell_state", "study")])

pheatmap(
  as.matrix(sample_dists),
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
  annotation_col  = anno_df,
  show_colnames   = FALSE,
  fontsize_row    = 4,
  main            = "Sample-to-sample distances (batch-corrected VST)"
)

################################################################################
# SECTION 4 – Differential expression analysis (DESeq2)
################################################################################

#### 4a. Fit the GLM ####

# Reference level = Proliferating
dds$cell_substate <- relevel(dds$cell_substate, ref = "Proliferating")
dds <- DESeq(dds)

plotDispEsts(dds)

#### 4b. Extract results for each CS/CQ substate vs Proliferating ####

senescence_substates <- c(
  "Contact_inhibited_CQ",
  "Serum_starved_CQ",
  "Oncogene_induced_CS",
  "Replicative_CS",
  "Stress_induced_CS"
)

# Helper to make a coefficient name that DESeq2 uses internally
make_coef <- function(substate) {
  paste0("cell_substate_", substate, "_vs_Proliferating")
}

deg_list <- lapply(
  setNames(senescence_substates, senescence_substates),
  function(substate) {
    res <- results(
      dds,
      contrast = c("cell_substate", substate, "Proliferating"),
      alpha    = 0.05
    )
    # LFC shrinkage
    coef_name <- resultsNames(dds)[grepl(substate, resultsNames(dds), fixed = TRUE)][1]
    if (!is.na(coef_name)) {
      res <- lfcShrink(dds, coef = coef_name, res = res, type = "apeglm")
    }
    dt <- as.data.table(res, keep.rownames = "gene")
    dt[, regulation := fcase(
      padj <= 0.05 & log2FoldChange >=  log2(1.5), "UP",
      padj <= 0.05 & log2FoldChange <= -log2(1.5), "DOWN",
      default = "NS"
    )]
    dt[, substate := substate]
    dt
  }
)

deg_all <- rbindlist(deg_list)

# Summary counts
deg_summary <- deg_all[, .(
  n_up   = sum(regulation == "UP",   na.rm = TRUE),
  n_down = sum(regulation == "DOWN", na.rm = TRUE)
), by = substate]
print(deg_summary)

################################################################################
# SECTION 5 – Volcano plots
################################################################################

make_volcano <- function(dt, title, lfc_thr = log2(1.5), fdr_thr = 0.05) {
  cols <- c("DOWN" = "royalblue3", "NS" = "grey80", "UP" = "firebrick3")
  top  <- dt[!is.na(padj)][order(padj)][1:40]
  ggplot(dt, aes(log2FoldChange, -log10(padj), colour = regulation)) +
    geom_point(alpha = 0.7, size = 1) +
    geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(fdr_thr),       linetype = "dashed", linewidth = 0.4) +
    geom_text_repel(data = top, aes(label = gene), size = 2.5,
                    max.overlaps = 15, show.legend = FALSE) +
    scale_colour_manual(values = cols) +
    labs(title = title, x = "log2 fold change", y = "-log10(FDR)",
         colour = "Change") +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(hjust = 0.5))
}

for (ss in senescence_substates) {
  print(make_volcano(deg_list[[ss]], title = ss))
}

################################################################################
# SECTION 6 – UpSet and Venn diagrams of DEG overlap
################################################################################

#### 6a. UpSet plot – upregulated genes ####

up_genes   <- deg_all[regulation == "UP",  .(gene, substate)]
down_genes <- deg_all[regulation == "DOWN", .(gene, substate)]

make_upset_dt <- function(gene_dt) {
  wide <- dcast(unique(gene_dt), gene ~ substate, fun.aggregate = length, value.var = "substate")
  wide[is.na(wide)] <- 0L
  as.data.frame(wide)
}

up_wide   <- make_upset_dt(up_genes)
down_wide <- make_upset_dt(down_genes)

upset(up_wide,   intersect = senescence_substates, name = "Upregulated DEGs",   width_ratio = 0.2)
upset(down_wide, intersect = senescence_substates, name = "Downregulated DEGs", width_ratio = 0.2)

#### 6b. Venn diagrams – all five senescence substates ####

venn_up_sets <- setNames(
  lapply(senescence_substates, function(ss) {
    unique(deg_all[substate == ss & regulation == "UP", gene])
  }),
  senescence_substates
)

venn_down_sets <- setNames(
  lapply(senescence_substates, function(ss) {
    unique(deg_all[substate == ss & regulation == "DOWN", gene])
  }),
  senescence_substates
)

ggvenn(venn_up_sets,
       fill_color = brewer.pal(length(senescence_substates), "Set2"),
       text_size = 3, set_name_size = 3) +
  labs(title = "Upregulated DEGs: all five senescence substates")

ggvenn(venn_down_sets,
       fill_color = brewer.pal(length(senescence_substates), "Set2"),
       text_size = 3, set_name_size = 3) +
  labs(title = "Downregulated DEGs: all five senescence substates")

cs_substates  <- c("Oncogene_induced_CS", "Replicative_CS", "Stress_induced_CS")
cq_substates  <- c("Contact_inhibited_CQ", "Serum_starved_CQ")

venn_cs_up_sets <- venn_up_sets[cs_substates]
venn_cs_down_sets <- venn_down_sets[cs_substates]
venn_cq_up_sets <- venn_up_sets[cq_substates]
venn_cq_down_sets <- venn_down_sets[cq_substates]

ggvenn(venn_cs_up_sets,
       fill_color = brewer.pal(length(cs_substates), "Set1"),
       text_size = 3, set_name_size = 3) +
  labs(title = "Upregulated DEGs: CS substates")

ggvenn(venn_cs_down_sets,
       fill_color = brewer.pal(length(cs_substates), "Set1"),
       text_size = 3, set_name_size = 3) +
  labs(title = "Downregulated DEGs: CS substates")

ggvenn(venn_cq_up_sets,
       fill_color = brewer.pal(length(cq_substates), "Pastel1")[1:length(cq_substates)],
       text_size = 4, set_name_size = 4) +
  labs(title = "Upregulated DEGs: CQ substates")

ggvenn(venn_cq_down_sets,
       fill_color = brewer.pal(length(cq_substates), "Pastel1")[1:length(cq_substates)],
       text_size = 4, set_name_size = 4) +
  labs(title = "Downregulated DEGs: CQ substates")

################################################################################
# SECTION 7 – Fisher's exact test: are CS and CQ substates enriched
#              for shared DEGs relative to chance?
################################################################################

# For each pair of senescence substates, ask:
# "Is the overlap in any DEG-direction combination larger than expected
# by chance?"
# We use a 2×2 Fisher's exact test (hypergeometric framing) and keep the full
# overlap breakdown for each comparison.

universe_genes <- unique(deg_all$gene)
N <- length(universe_genes)

run_fisher <- function(set_a, set_b, all_genes = universe_genes) {
  overlap_genes <- intersect(set_a, set_b)
  a_only  <- length(setdiff(set_a, set_b))
  b_only  <- length(setdiff(set_b, set_a))
  both    <- length(overlap_genes)
  neither <- length(all_genes) - length(union(set_a, set_b))
  mat <- matrix(c(both, a_only, b_only, neither), nrow = 2)
  ft  <- fisher.test(mat, alternative = "greater")
  data.table(
    overlap       = both,
    a_only        = a_only,
    b_only        = b_only,
    neither       = neither,
    overlap_genes = paste(overlap_genes, collapse = ", "),
    odds_ratio    = unname(ft$estimate),
    p_value       = ft$p.value
  )
}

substate_pairs <- combn(senescence_substates, 2, simplify = FALSE)
direction_pairs <- c("UP__UP", "UP__DOWN", "DOWN__UP", "DOWN__DOWN")

fisher_results <- rbindlist(lapply(direction_pairs, function(direction_pair) {
  directions <- strsplit(direction_pair, "__", fixed = TRUE)[[1]]
  direction_a <- directions[1]
  direction_b <- directions[2]
  rbindlist(lapply(substate_pairs, function(pair) {
    substate_a <- pair[1]
    substate_b <- pair[2]
    genes_a <- deg_all[substate == substate_a & regulation == direction_a, gene]
    genes_b <- deg_all[substate == substate_b & regulation == direction_b, gene]
    res <- run_fisher(genes_a, genes_b)
    data.table(
      regulation_a = direction_a,
      regulation_b = direction_b,
      substate_a   = substate_a,
      substate_b   = substate_b,
      n_a          = length(genes_a),
      n_b          = length(genes_b),
      res
    )
  }))
}))

fisher_results[, p_adj := p.adjust(p_value, method = "BH")]
fisher_results[, sig_stars := fifelse(p_adj <= 0.001, "***",
                               fifelse(p_adj <= 0.01,  "**",
                               fifelse(p_adj <= 0.05,  "*", "")))]
fisher_results[, direction_pair := factor(
  paste(regulation_a, "vs", regulation_b),
  levels = c("UP vs UP", "UP vs DOWN", "DOWN vs UP", "DOWN vs DOWN")
)]
fisher_results[, pair_label := factor(
  paste(substate_a, "vs", substate_b),
  levels = vapply(substate_pairs, function(pair) paste(pair[1], "vs", pair[2]), character(1))
)]

max_finite_or <- max(fisher_results[is.finite(odds_ratio), odds_ratio], na.rm = TRUE)
fisher_results[, odds_ratio_plot := fifelse(is.finite(odds_ratio), odds_ratio, max_finite_or)]
fisher_results[, odds_ratio_plot := pmax(odds_ratio_plot, 1e-6)]
fisher_results[, odds_ratio_label := fifelse(
  is.finite(odds_ratio),
  sprintf("%.1f", ceiling(odds_ratio * 10) / 10),
  "Inf"
)]
fisher_results[, tile_label := paste0(odds_ratio_label, sig_stars)]

print(fisher_results[order(-odds_ratio_plot)][,
  .(regulation_a, regulation_b, substate_a, substate_b,
    odds_ratio, p_value, p_adj, sig_stars, overlap)
])

p_fisher_tiles <- ggplot(
  fisher_results,
  aes(x = pair_label, y = direction_pair, fill = odds_ratio_plot)
) +
  geom_tile(color = "white", linewidth = 0.6) +
  geom_text(aes(label = tile_label), size = 3.2, fontface = "bold") +
  scale_fill_gradient2(
    low = "#2166ac",
    mid = "#f7f7f7",
    high = "#b2182b",
    midpoint = 1,
    trans = "log2",
    name = "Odds ratio"
  ) +
  labs(
    title = "Pairwise DEG-overlap enrichment across substates",
    subtitle = "Tile labels show odds ratio (rounded up) and BH-significance stars",
    x = "Substate pair",
    y = "Direction comparison"
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "right"
  )
print(p_fisher_tiles)

################################################################################
# SECTION 8 – Functional enrichment: GO, KEGG, MSigDB
################################################################################

# Run the same enrichment workflow on a named set of DEG lists:
#   1. Core CS-UP genes shared by all three CS substates
#   2. Core CS-DOWN genes shared by all three CS substates
#   3. Every individual substate-specific UP list
#   4. Every individual substate-specific DOWN list
cs_up_per_substate <- lapply(cs_substates, function(s) {
  unique(deg_all[substate == s & regulation == "UP", gene])
})
cs_down_per_substate <- lapply(cs_substates, function(s) {
  unique(deg_all[substate == s & regulation == "DOWN", gene])
})
cs_up_core <- Reduce(intersect, cs_up_per_substate)
cs_down_core <- Reduce(intersect, cs_down_per_substate)

cat("Core CS-upregulated genes (all three CS substates):", length(cs_up_core), "\n")
cat("Core CS-downregulated genes (all three CS substates):", length(cs_down_core), "\n")

background <- unique(deg_all$gene)

gene_lists_for_enrichment <- c(
  list(
    core_cs_up = cs_up_core,
    core_cs_down = cs_down_core
  ),
  setNames(
    lapply(senescence_substates, function(ss) {
      unique(deg_all[substate == ss & regulation == "UP", gene])
    }),
    paste0(senescence_substates, "__UP")
  ),
  setNames(
    lapply(senescence_substates, function(ss) {
      unique(deg_all[substate == ss & regulation == "DOWN", gene])
    }),
    paste0(senescence_substates, "__DOWN")
  )
)

gene_lists_for_enrichment <- gene_lists_for_enrichment[
  vapply(gene_lists_for_enrichment, length, integer(1)) > 0
]

list_sizes <- data.table(
  gene_list = names(gene_lists_for_enrichment),
  n_genes = vapply(gene_lists_for_enrichment, length, integer(1))
)
print(list_sizes[order(-n_genes)])

#### 8a. GO, KEGG and MSigDB enrichment helpers ####

msig_h <- msigdbr(species = "Homo sapiens", category = "H")
msig_h_list <- msig_h[, c("gs_name", "gene_symbol")]

msig_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
msig_c2_list <- msig_c2[, c("gs_name", "gene_symbol")]

bg_entrez <- bitr(background, fromType = "SYMBOL", toType = "ENTREZID",
                  OrgDb = org.Hs.eg.db)
bg_entrez <- unique(bg_entrez$ENTREZID)

run_go_enrichment <- function(genes, label, background_genes) {
  if (length(genes) < 5) {
    message("Skipping GO for ", label, ": fewer than 5 genes.")
    return(NULL)
  }
  ego <- enrichGO(
    gene          = genes,
    universe      = background_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "SYMBOL",
    ont           = "ALL",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2
  )
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0) {
    message("No GO terms enriched for ", label, ".")
    return(NULL)
  }
  ego_simplified <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
  ego_simplified <- pairwise_termsim(ego_simplified)
  print(dotplot(ego_simplified, showCategory = 25,
                title = paste("GO ORA -", label)))
  print(treeplot(ego_simplified, showCategory = 30))
  ego_simplified
}

run_kegg_enrichment <- function(genes, label, background_entrez) {
  if (length(genes) < 5) {
    message("Skipping KEGG for ", label, ": fewer than 5 genes.")
    return(NULL)
  }
  gene2entrez <- bitr(genes, fromType = "SYMBOL", toType = "ENTREZID",
                      OrgDb = org.Hs.eg.db)
  gene2entrez <- unique(gene2entrez$ENTREZID)
  if (length(gene2entrez) == 0) {
    message("Skipping KEGG for ", label, ": no Entrez IDs mapped.")
    return(NULL)
  }
  ekegg <- enrichKEGG(
    gene          = gene2entrez,
    universe      = background_entrez,
    organism      = "hsa",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2
  )
  if (is.null(ekegg) || nrow(as.data.frame(ekegg)) == 0) {
    message("No KEGG pathways enriched for ", label, ".")
    return(NULL)
  }
  print(dotplot(ekegg, showCategory = 20, title = paste("KEGG -", label)))
  ekegg
}

run_msig_enrichment <- function(genes, label, background_genes, term2gene, collection_label) {
  if (length(genes) < 5) {
    message("Skipping ", collection_label, " for ", label, ": fewer than 5 genes.")
    return(NULL)
  }
  em <- enricher(
    gene          = genes,
    universe      = background_genes,
    TERM2GENE     = term2gene,
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05
  )
  if (is.null(em) || nrow(as.data.frame(em)) == 0) {
    message("No ", collection_label, " terms enriched for ", label, ".")
    return(NULL)
  }
  print(dotplot(em, showCategory = 20,
                title = paste(collection_label, "-", label)))
  em
}

enrichment_results <- lapply(names(gene_lists_for_enrichment), function(list_name) {
  genes <- gene_lists_for_enrichment[[list_name]]
  cat("Running enrichment for", list_name, "(", length(genes), "genes )\n")
  list(
    genes = genes,
    go = run_go_enrichment(genes, list_name, background),
    kegg = run_kegg_enrichment(genes, list_name, bg_entrez),
    hallmark = run_msig_enrichment(
      genes, list_name, background, msig_h_list, "MSigDB Hallmarks"
    ),
    c2 = run_msig_enrichment(
      genes, list_name, background, msig_c2_list, "MSigDB C2"
    )
  )
})
names(enrichment_results) <- names(gene_lists_for_enrichment)

dotplot(enrichment_results$core_cs_down$go,
        showCategory = 15)


dotplot(enrichment_results$Oncogene_induced_CS__UP$go,
        showCategory = 15)

################################################################################
# SECTION 9 – BioMart: human DEGs with 1-to-1 mouse orthologs
################################################################################

# ---------------------------------------------------------------------------- #
# Extract data for selected genes
# ---------------------------------------------------------------------------- #

genes_of_interest <- c("TP53", "CDKN2A", "HMGA1", "IL1B")

goi_dt <- deg_all[gene %in% genes_of_interest,
                  .(gene, substate, log2FoldChange, padj)]

sig_label <- function(padj) {
  ifelse(is.na(padj), "",
  ifelse(padj < 0.001, "***",
  ifelse(padj < 0.01,  "**",
  ifelse(padj < 0.05,  "*", "ns"))))
}

# Add significance label and factor order
goi_dt[, sig_star  := sig_label(padj)]

# ---------------------------------------------------------------------------- #
# Plot
# ---------------------------------------------------------------------------- #

# Diverging colour scale centred at 0 (blue = down, red = up)
lfc_limit <- max(abs(goi_dt$log2FoldChange), na.rm = TRUE)

p <- ggplot(goi_dt, aes(x = substate, y = gene, fill = log2FoldChange)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  geom_text(aes(label = sig_star), size = 4, colour = "grey10") +
  scale_fill_gradient2(
    low      = "royalblue3",
    mid      = "white",
    high     = "firebrick3",
    midpoint = 0,
    limits   = c(-lfc_limit, lfc_limit),
    name     = "log2 fold\nchange"
  ) +
  labs(
    title    = "Log2 fold change of genes of interest vs Proliferating",
    subtitle = "* p<0.05   ** p<0.01   *** p<0.001   ns = not significant",
    x        = "Condition",
    y        = "Gene"
  ) +
  theme_bw() +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(face = "italic", size = 10),
    panel.grid       = element_blank(),
    legend.position  = "right"
  )

print(p)

################################################################################
# END OF INSTRUCTOR SCRIPT
################################################################################
