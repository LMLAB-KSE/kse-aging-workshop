################################################################################
# STUDENT SCRIPT
# Cross-study senescence RNA-seq workshop
# Bioinformatics & Ageing Workshop
#
# This script mirrors the instructor workflow, but several implementation blocks
# have been replaced by TODO prompts. Fill them in as you work through the
# workshop.
#
# Dataset: 230 human RNA-seq samples from ~40 public studies,
# covering three cell states: Proliferating, Quiescence (CQ),
# and Cellular Senescence (CS), with six substates.
#
# Data files (in data/bulk):
#   senescence_counts.csv   - raw count matrix (genes x samples)
#   senescence_metadata.csv - sample metadata table
################################################################################

#### 0. Load libraries ####

library(DESeq2)
library(limma)
library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(data.table)
library(ComplexUpset)
library(ggvenn)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)
library(msigdbr)
library(biomaRt)
library(apeglm)

################################################################################
# SECTION 1 - Load the data
################################################################################

#### 1a. Read raw counts and metadata ####

# TODO:
# 1. Read the count matrix from data/bulk/senescence_counts.csv
# 2. Read the metadata table from data/bulk/senescence_metadata.csv
# 3. Use row.names = 1 and check.names = FALSE for both files
counts_mat <- NULL
metadata <- NULL

# TODO:
# Check that the count-matrix columns and metadata rows are in the same order.
# Use stopifnot() with identical().

# Quick look at the data
dim(counts_mat)
head(metadata[, c("study", "cell_state", "cell_substate")])
table(metadata$cell_substate)

#### 1b. Build a DESeqDataSet ####

# TODO:
# Clean metadata$cell_substate so that spaces and hyphens become underscores.
# Then convert it to a factor with this level order:
#   Proliferating
#   Contact_inhibited_CQ
#   Serum_starved_CQ
#   Oncogene_induced_CS
#   Replicative_CS
#   Stress_induced_CS
#
# Also convert metadata$study to a factor.

# TODO:
# Build a DESeqDataSetFromMatrix using:
#   countData = counts_mat
#   colData   = metadata
#   design    = ~ study + cell_substate
dds <- NULL

cat("DESeqDataSet built:", dim(dds), "genes x samples\n")

################################################################################
# SECTION 2 - Normalisation, PCA and batch correction
################################################################################

#### 2a. Filter lowly expressed genes ####

# TODO:
# Keep genes with at least 10 counts in the smallest cell_substate group.
# Hints:
#   - smallest_group <- min(table(metadata$cell_substate))
#   - counts(dds) gives the raw count matrix inside the DESeqDataSet
#   - subset dds to keep only the selected genes

cat("Genes after filtering:", nrow(dds), "\n")

#### 2b. VST normalisation (blind) ####

# TODO:
# Run vst(dds, blind = TRUE) and store the result in vsd
vsd <- NULL

#### 2c. PCA BEFORE batch correction ####

# TODO:
# Compute PCA coordinates with plotPCA(..., returnData = TRUE, ntop = 500)
# using study and cell_substate as intgroup variables.
pca_raw <- NULL
pct_var <- NULL

# TODO:
# Make a PCA plot before correction.
# Suggested mapping:
#   x = PC1, y = PC2
#   colour = cell_state
#   shape = cell_substate
# Store the plot in p_before and print it.

#### 2d. Batch-corrected VST via limma::removeBatchEffect ####

# TODO:
# Create a design matrix that protects cell_substate while removing study.
# Hints:
#   - model.matrix(~ cell_substate, data = as.data.frame(colData(vsd)))
#   - make a copy of vsd called vsd_corrected
#   - replace assay(vsd_corrected) with removeBatchEffect(...)
protect_design <- NULL
vsd_corrected <- NULL

#### 2e. PCA AFTER batch correction ####

abbrev_labels <- c(
  "Proliferating"        = "Proliferating",
  "Contact_inhibited_CQ" = "CICQ",
  "Serum_starved_CQ"     = "SSCQ",
  "Oncogene_induced_CS"  = "OIS",
  "Replicative_CS"       = "RS",
  "Stress_induced_CS"    = "SIPS"
)

# TODO:
# Recompute PCA on the corrected object and add a shortened substate label
# column using abbrev_labels. Then make:
#   1. a PCA coloured by substate_label
#   2. a PCA coloured by study

################################################################################
# SECTION 3 - Hierarchical clustering of samples
################################################################################

# TODO:
# 1. Compute Euclidean distances between samples from assay(vsd_corrected)
# 2. Build an annotation data frame with cell_substate, cell_state, and study
# 3. Plot a heatmap with pheatmap()

################################################################################
# SECTION 4 - Differential expression analysis (DESeq2)
################################################################################

#### 4a. Fit the GLM ####

# TODO:
# Relevel cell_substate so Proliferating is the reference level.
# Then run DESeq(dds) and plot the dispersion estimates.

#### 4b. Extract results for each CS/CQ substate vs Proliferating ####

senescence_substates <- c(
  "Contact_inhibited_CQ",
  "Serum_starved_CQ",
  "Oncogene_induced_CS",
  "Replicative_CS",
  "Stress_induced_CS"
)

# Helper to make the expected coefficient name
make_coef <- function(substate) {
  paste0("cell_substate_", substate, "_vs_Proliferating")
}

# TODO:
# Build deg_list as a named list, one results table per substate.
# For each substate:
#   - run results(dds, contrast = c("cell_substate", substate, "Proliferating"))
#   - find the matching coefficient name in resultsNames(dds)
#   - run lfcShrink(..., type = "apeglm") when a coefficient is available
#   - convert to a data.table with gene names in a "gene" column
#   - classify each gene as UP / DOWN / NS using:
#       padj <= 0.05 and abs(log2FC) threshold of log2(1.5)
#   - add a substate column
deg_list <- NULL

# TODO:
# Combine the list into one long table called deg_all.
# Then summarise the number of UP and DOWN genes per substate in deg_summary.
deg_all <- NULL
deg_summary <- NULL
print(deg_summary)

################################################################################
# SECTION 5 - Volcano plots
################################################################################

make_volcano <- function(dt, title, lfc_thr = log2(1.5), fdr_thr = 0.05) {
  cols <- c("DOWN" = "royalblue3", "NS" = "grey80", "UP" = "firebrick3")
  top  <- dt[!is.na(padj)][order(padj)][1:40]
  ggplot(dt, aes(log2FoldChange, -log10(padj), colour = regulation)) +
    geom_point(alpha = 0.7, size = 1) +
    geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(fdr_thr), linetype = "dashed", linewidth = 0.4) +
    geom_text_repel(data = top, aes(label = gene), size = 2.5,
                    max.overlaps = 15, show.legend = FALSE) +
    scale_colour_manual(values = cols) +
    labs(title = title, x = "log2 fold change", y = "-log10(FDR)",
         colour = "Change") +
    theme_bw() +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(hjust = 0.5))
}

# TODO:
# Loop over senescence_substates and print one volcano plot per substate.

################################################################################
# SECTION 6 - UpSet and Venn diagrams of DEG overlap
################################################################################

#### 6a. UpSet plot ####

# TODO:
# 1. Create separate tables for upregulated and downregulated genes
# 2. Write a helper that converts long-format gene/substate data into a wide
#    presence/absence table suitable for ComplexUpset
# 3. Make UpSet plots for UP and DOWN genes

#### 6b. Venn diagrams ####

# TODO:
# Build named gene sets for:
#   - all five senescence substates (UP and DOWN)
#   - the three CS substates only (UP and DOWN)
#   - the two CQ substates only (UP and DOWN)
# Then plot the corresponding ggvenn diagrams.

cs_substates <- c("Oncogene_induced_CS", "Replicative_CS", "Stress_induced_CS")
cq_substates <- c("Contact_inhibited_CQ", "Serum_starved_CQ")

################################################################################
# SECTION 7 - Fisher's exact test on DEG overlap
################################################################################

# Goal:
# Compare every pair of senescence substates across four direction
# combinations:
#   UP vs UP
#   UP vs DOWN
#   DOWN vs UP
#   DOWN vs DOWN
#
# For each case, run a Fisher's exact test on the overlap.

universe_genes <- unique(deg_all$gene)

# TODO:
# Write a helper function run_fisher(set_a, set_b, all_genes = universe_genes)
# that returns:
#   overlap, a_only, b_only, neither, overlap_genes, odds_ratio, p_value

substate_pairs <- combn(senescence_substates, 2, simplify = FALSE)
direction_pairs <- c("UP__UP", "UP__DOWN", "DOWN__UP", "DOWN__DOWN")

# TODO:
# Build fisher_results for all substate pairs x direction pairs.
# Then:
#   - add BH-adjusted p-values
#   - create significance stars
#   - create factor columns for plotting
#   - make a tile plot where fill = odds ratio and text = OR + stars
fisher_results <- NULL

################################################################################
# SECTION 8 - Functional enrichment: GO, KEGG, MSigDB
################################################################################

# Goal:
# Build a named collection of gene lists and run the same enrichment workflow
# on each one.
#
# Suggested lists:
#   - core_cs_up
#   - core_cs_down
#   - one UP list per senescence substate
#   - one DOWN list per senescence substate

# TODO:
# Construct cs_up_core and cs_down_core from the intersection of the three
# CS-substate UP and DOWN gene sets.

background <- unique(deg_all$gene)

# TODO:
# Create gene_lists_for_enrichment as a named list of gene vectors.
gene_lists_for_enrichment <- NULL

# TODO:
# Load Hallmark and C2 MSigDB collections and prepare TERM2GENE tables.
# Also map the background genes to Entrez IDs for KEGG.

# TODO:
# Write helper functions to run:
#   - GO enrichment
#   - KEGG enrichment
#   - MSigDB Hallmark enrichment
#   - MSigDB C2 enrichment
# on one gene list at a time.

# TODO:
# Iterate over gene_lists_for_enrichment and store the results in a nested list
# called enrichment_results. Keep one entry per gene list.
enrichment_results <- NULL

# Example once enrichment_results exists:
# if (!is.null(enrichment_results$core_cs_up$hallmark)) {
#   dotplot(enrichment_results$core_cs_up$hallmark,
#           showCategory = 15,
#           title = "MSigDB Hallmarks - core_cs_up")
# }

################################################################################
# SECTION 9 - Gene-level summary plot
################################################################################

# Example task:
# Make a tile plot for a small set of genes of interest across substates,
# showing log2 fold change and significance stars.

genes_of_interest <- c("TP53", "CDKN2A", "HMGA1", "IL1B")

# TODO:
# 1. Subset deg_all to genes_of_interest
# 2. Add significance labels based on padj
# 3. Plot a heatmap-style tile plot of log2FoldChange by gene and substate

################################################################################
# END OF STUDENT SCRIPT
################################################################################
