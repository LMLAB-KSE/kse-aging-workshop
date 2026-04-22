#### Script header and instructions ####

# Filtering and quality control on samples and genes

# Replace all occurrences of "your_code_here" with your code.

# Refer to the DESeq2 vignette for additional information and help

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(recount3)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)

#### Read rse object created in task 2 ####

rse_senescence <- readRDS("data/task2/rse_senescence_with_irr.rds")

#### Filter irrelevant samples ####

# For simplicity, keep only keratinocyte samples.

# Display the cell types present in the `rse` object.
table(colData(rse_senescence)$sra_attribute.cell_type)

# Subset the object to keep primary epidermal keratinocytes only.
rse_senescence <- rse_senescence[
    ,
    rse_senescence$sra_attribute.cell_type == "Primary epidermal keratinocytes"
]

# We want a time-course analysis from proliferating cells
# to post-irradiation time points.

# Check that retained samples have non-`NA` time-point values.
colData(rse_senescence)$irr_day
table(colData(rse_senescence)$irr_info)

#### Create DESeq2 objects with an appropriate design matrix ####

# DESeq2 accepts different input formats, and it works well with an `rse`.
# `DESeqDataSet` is a subclass of `RangedSummarizedExperiment`.

# When creating a DESeq object from our `rse`, we must use the correct count
# matrix (we have both base-level counts and read counts).

# Display the names of count matrices currently stored in `assays(rse)`.
assayNames(rse_senescence)

# Reorder assays to place `"counts"` first.
# Careful: `assay` and `assays` are different functions.
assays(rse_senescence) <- assays(rse_senescence)[c("counts", "raw_counts")]

# We need to tell DESeq2 how counts depend on sample covariates.
# Here, we study the effect of time after irradiation.
# Two approaches are possible:
#        1) Treat time points as factors (no regression).
#        2) Treat time points as numeric values (regression).
# For simplicity, we use approach (1).

# Create the DESeq2 object with the design for case (1).
dds_senescence <- DESeqDataSet(rse_senescence, design = ~ irr_info)

#### Filtering lowly-expressed genes ####

# The object contains many genes that are not expressed or lowly expressed.
# It is useful to filter them out.
# A common rule is to keep genes with at least 10 counts in a number
# of samples equal to the smallest group size.

# Compute the smallest group size.
smallest_group_size <- min(table(colData(dds_senescence)$irr_info))

# Identify genes to keep.
keep <- rowSums(counts(dds_senescence) >= 10) >= smallest_group_size

# Filter the `dds` object.
dds_senescence <- dds_senescence[keep, ]

# Display the number of genes remaining after filtering.
length(rowRanges(dds_senescence))

# Display the distribution of remaining gene types.
sort(table(rowRanges(dds_senescence)$gene_type), decreasing = TRUE)

#### Variance stabilization and QC ####

# Perform variance stabilization with DESeq2 `vst()`.
# Use the appropriate value for the `blind` argument.
vsd_senescence <- vst(dds_senescence, blind = TRUE)

# Display samples by the first two PCs and interpret the structure.
plotPCA(vsd_senescence, intgroup = c("irr_info"))

# Compute Euclidean distances between samples.
sample_dists <- dist(t(assay(vsd_senescence)))

# Display the distance matrix with sample clustering.
pheatmap(
  as.matrix(sample_dists),
  clustering_distance_rows = sample_dists,
  clustering_distance_cols = sample_dists,
  color = colorRampPalette(rev(brewer.pal(9, "Blues")))(255),
  annotation_col = as.data.frame(
    colData(vsd_senescence)[, "irr_info", drop = FALSE]
  )
)

#### Adding batch information ####

# The plots above suggest a batch effect (confirmed from other sources).
# Add a new sample-metadata column to account for it.
# Use PCA coordinates to annotate samples.

# Use `plotPCA()` with `returnData = TRUE` to retrieve PCA coordinates.
pca_data <- plotPCA(vsd_senescence, intgroup = c("irr_info"), returnData = TRUE)

# Use the PCA pattern to split samples into two groups
# (batch "A" and batch "B"), then store it in `pca_data`.
pca_data$batch <- ifelse(
  pca_data$PC2 < 0, "A", "B"
)

# Add this batch label back to the original `rse` object.

# Confirm that rows in `pca_data` and `colData(rse_senescence)` are aligned.
identical(
  pca_data$sra_attribute.Alias,
  colData(rse_senescence)$sra_attribute.Alias
)

# Add batch information to `rse` sample metadata.
colData(rse_senescence)$batch <- pca_data$batch

#### Create a new DESeq2 object with batch information ####

# Create a DESeq2 object with a batch-adjusted design.
dds_senescence <- DESeqDataSet(rse_senescence, design = ~ irr_info + batch)

# Filter lowly expressed genes.
smallest_group_size <- min(table(colData(dds_senescence)$irr_info))
keep <- rowSums(counts(dds_senescence) >= 10) >= smallest_group_size
dds_senescence <- dds_senescence[keep, ]

# Recomputing `vsd` as above gives the same transformed values,
# but now we can display samples by batch to check the assignments.
vsd_senescence <- vst(dds_senescence, blind = TRUE)
plotPCA(vsd_senescence, intgroup = c("batch"))

#### Save the DESeq object for later use ####

saveRDS(dds_senescence, file = "data/task4/dds_senescence.rds")

#### Bonus question ####

# Adding batch to the design formula does not affect computation of
# blind variance-stabilized data. This is expected.
# However, in some cases we may want batch-corrected `vsdata`.

# Bonus: propose and implement a method to obtain batch-corrected `vsdata`,
# then display its PCA plot.
