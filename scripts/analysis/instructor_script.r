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
# Data files (in the working directory):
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

counts_mat <- read.csv("senescence_counts.csv", row.names = 1, check.names = FALSE)
metadata   <- read.csv("senescence_metadata.csv", row.names = 1, check.names = FALSE)

# Make sure columns of counts match rows of metadata (same order).
stopifnot(identical(colnames(counts_mat), rownames(metadata)))

# Quick look at the data
dim(counts_mat)   # 14194 genes x 230 samples
head(metadata[, c("study", "cell_state", "cell_substate")])

# How many samples per cell substate?
table(metadata$cell_substate)

#### 1b. Build a DESeqDataSet ####

# Convert metadata columns used as factors
metadata$cell_substate <- factor(
  metadata$cell_substate,
  levels = c("Proliferating",
             "Contact-inhibited CQ", "Serum-starved CQ",
             "Oncogene-induced CS",  "Replicative CS", "Stress-induced CS")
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

# Extract PCA coordinates for plotting
pca_raw <- plotPCA(vsd, intgroup = c("study", "cell_substate"), returnData = TRUE)
pct_var  <- round(100 * attr(pca_raw, "percentVar"))

p_before <- ggplot(pca_raw, aes(PC1, PC2, colour = study, shape = cell_substate)) +
  geom_point(size = 2.5, alpha = 0.8) +
  xlab(paste0("PC1: ", pct_var[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var[2], "% variance")) +
  labs(title = "PCA – before batch correction") +
  theme_bw() +
  theme(legend.text = element_text(size = 7),
        legend.key.size = unit(0.4, "cm"))
print(p_before)

#### 2d. Batch-corrected VST via limma::removeBatchEffect ####

vsd_corrected <- vsd  # copy the VST object
assay(vsd_corrected) <- limma::removeBatchEffect(
  assay(vsd),
  batch = vsd$study
)

#### 2e. PCA AFTER batch correction ####

pca_corr <- plotPCA(vsd_corrected, intgroup = c("study", "cell_substate"), returnData = TRUE)
pct_var_c <- round(100 * attr(pca_corr, "percentVar"))

p_after <- ggplot(pca_corr, aes(PC1, PC2, colour = cell_substate, shape = cell_substate)) +
  geom_point(size = 2.5, alpha = 0.8) +
  xlab(paste0("PC1: ", pct_var_c[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var_c[2], "% variance")) +
  labs(title = "PCA – after study batch correction") +
  theme_bw()
print(p_after)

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
  "Contact-inhibited CQ",
  "Serum-starved CQ",
  "Oncogene-induced CS",
  "Replicative CS",
  "Stress-induced CS"
)

# Helper to make a coefficient name that DESeq2 uses internally
make_coef <- function(substate) {
  paste0("cell_substate_", gsub("[ -]", ".", substate), "_vs_Proliferating")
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
    coef_name <- resultsNames(dds)[
      grepl(gsub("[ -]", "\\.", substate), resultsNames(dds))
    ][1]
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
  top  <- dt[!is.na(padj)][order(padj)][1:20]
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

#### 6b. Venn diagram – CS vs CQ substates (UP genes) ####

cs_substates  <- c("Oncogene-induced CS", "Replicative CS", "Stress-induced CS")
cq_substates  <- c("Contact-inhibited CQ", "Serum-starved CQ")

venn_sets <- list(
  CS_up  = unique(deg_all[substate %in% cs_substates  & regulation == "UP",  gene]),
  CQ_up  = unique(deg_all[substate %in% cq_substates  & regulation == "UP",  gene]),
  CS_dn  = unique(deg_all[substate %in% cs_substates  & regulation == "DOWN", gene]),
  CQ_dn  = unique(deg_all[substate %in% cq_substates  & regulation == "DOWN", gene])
)

ggvenn(venn_sets[c("CS_up", "CQ_up")],
       fill_color = c("firebrick3", "royalblue3"),
       text_size = 4, set_name_size = 4) +
  labs(title = "Upregulated DEGs: CS vs CQ")

ggvenn(venn_sets[c("CS_dn", "CQ_dn")],
       fill_color = c("firebrick3", "royalblue3"),
       text_size = 4, set_name_size = 4) +
  labs(title = "Downregulated DEGs: CS vs CQ")

################################################################################
# SECTION 7 – Fisher's exact test: are CS and CQ substates enriched
#              for shared DEGs relative to chance?
################################################################################

# For each pair (CS substate, CQ substate), ask:
# "Is the overlap in upregulated DEGs larger than expected by chance?"
# We use a 2×2 Fisher's exact test (hypergeometric framing).

universe_genes <- unique(deg_all$gene)
N <- length(universe_genes)

run_fisher <- function(set_a, set_b, all_genes = universe_genes) {
  a_only  <- length(setdiff(set_a, set_b))
  b_only  <- length(setdiff(set_b, set_a))
  both    <- length(intersect(set_a, set_b))
  neither <- length(all_genes) - length(union(set_a, set_b))
  mat <- matrix(c(both, a_only, b_only, neither), nrow = 2)
  ft  <- fisher.test(mat, alternative = "greater")
  data.frame(
    overlap = both,
    odds_ratio = ft$estimate,
    p_value    = ft$p.value
  )
}

fisher_results <- rbindlist(lapply(cs_substates, function(cs_s) {
  rbindlist(lapply(cq_substates, function(cq_s) {
    cs_up <- deg_all[substate == cs_s & regulation == "UP", gene]
    cq_up <- deg_all[substate == cq_s & regulation == "UP", gene]
    res <- run_fisher(cs_up, cq_up)
    data.table(CS_substate = cs_s, CQ_substate = cq_s, res)
  }))
}))

print(fisher_results)

################################################################################
# SECTION 8 – Functional enrichment: GO, KEGG, MSigDB
################################################################################

# We demonstrate enrichment on the genes consistently upregulated across
# ALL CS substates (intersection of UP gene sets).
cs_up_per_substate <- lapply(cs_substates, function(s)
  deg_all[substate == s & regulation == "UP", gene]
)
cs_up_core <- Reduce(intersect, cs_up_per_substate)
cat("Core CS-upregulated genes (all three CS substates):", length(cs_up_core), "\n")

background <- unique(deg_all$gene)

#### 8a. GO over-representation ####

ego <- enrichGO(
  gene        = cs_up_core,
  universe    = background,
  OrgDb       = org.Hs.eg.db,
  keyType     = "SYMBOL",
  ont         = "ALL",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)
ego_simplified <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
ego_simplified <- pairwise_termsim(ego_simplified)

dotplot(ego_simplified, showCategory = 25, title = "GO ORA – Core CS UP genes")
treeplot(ego_simplified, showCategory = 30, title  = "GO ORA – Core CS UP genes")

#### 8b. KEGG pathway enrichment ####

# KEGG requires Entrez IDs
gene2entrez <- bitr(cs_up_core, fromType = "SYMBOL", toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
bg_entrez   <- bitr(background, fromType = "SYMBOL", toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)

ekegg <- enrichKEGG(
  gene          = gene2entrez$ENTREZID,
  universe      = bg_entrez$ENTREZID,
  organism      = "hsa",
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

dotplot(ekegg, showCategory = 20, title = "KEGG – Core CS UP genes")

#### 8c. MSigDB enrichment (Hallmarks) ####

msig_h <- msigdbr(species = "Homo sapiens", category = "H") # Hallmark gene sets
msig_h_list <- msig_h[, c("gs_name", "gene_symbol")]

em_h <- enricher(
  gene       = cs_up_core,
  universe   = background,
  TERM2GENE  = msig_h_list,
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05
)

dotplot(em_h, showCategory = 20, title = "MSigDB Hallmarks – Core CS UP genes")

# Also test C2 curated gene sets (includes REACTOME, BIOCARTA, etc.)
msig_c2 <- msigdbr(species = "Homo sapiens", category = "C2")
msig_c2_list <- msig_c2[, c("gs_name", "gene_symbol")]

em_c2 <- enricher(
  gene       = cs_up_core,
  universe   = background,
  TERM2GENE  = msig_c2_list,
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05
)
dotplot(em_c2, showCategory = 20, title = "MSigDB C2 – Core CS UP genes")

################################################################################
# SECTION 9 – BioMart: human DEGs with 1-to-1 mouse orthologs
################################################################################

# Connect to Ensembl
human_mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mouse_mart <- useMart("ensembl", dataset = "mmusculus_gene_ensembl")

# Retrieve human → mouse homology data for our CS core UP genes
homologs <- getLDS(
  attributes  = c("hgnc_symbol", "ensembl_gene_id"),
  filters     = "hgnc_symbol",
  values      = cs_up_core,
  mart        = human_mart,
  attributesL = c("mgi_symbol", "ensembl_gene_id",
                  "mmusculus_homolog_orthology_type"),
  martL       = mouse_mart,
  uniqueRows  = TRUE
)

colnames(homologs) <- c("human_symbol", "human_ensembl",
                         "mouse_symbol",  "mouse_ensembl",
                         "orthology_type")

# Keep only 1-to-1 orthologs
one_to_one <- homologs[homologs$orthology_type == "ortholog_one2one", ]
cat("Core CS UP genes with 1-to-1 mouse orthologs:",
    length(unique(one_to_one$human_symbol)), "of", length(cs_up_core), "\n")

# Show the proportion
prop_conserved <- length(unique(one_to_one$human_symbol)) / length(cs_up_core)
cat(sprintf("%.1f%% of core CS UP genes are conserved in mouse (1:1)\n",
            prop_conserved * 100))

# Optional: compare to background rate
all_bg_homologs <- getLDS(
  attributes  = c("hgnc_symbol"),
  filters     = "hgnc_symbol",
  values      = background,
  mart        = human_mart,
  attributesL = c("mgi_symbol", "mmusculus_homolog_orthology_type"),
  martL       = mouse_mart,
  uniqueRows  = TRUE
)
colnames(all_bg_homologs) <- c("human_symbol", "mouse_symbol", "orthology_type")
bg_one_to_one <- all_bg_homologs[all_bg_homologs$orthology_type == "ortholog_one2one", ]

# Fisher's exact test: are core CS UP genes enriched for 1-to-1 orthologs?
n_cs_1to1   <- length(unique(one_to_one$human_symbol))
n_cs_not    <- length(cs_up_core) - n_cs_1to1
n_bg_1to1   <- length(unique(bg_one_to_one$human_symbol)) - n_cs_1to1
n_bg_not    <- (length(background) - length(cs_up_core)) - n_bg_1to1

mat_homology <- matrix(c(n_cs_1to1, n_cs_not, n_bg_1to1, n_bg_not), nrow = 2,
                       dimnames = list(c("1-to-1", "other"),
                                       c("CS_core", "background")))
ft_homology <- fisher.test(mat_homology)
cat("Fisher test – enrichment for 1:1 orthologs in core CS UP genes:\n")
cat(sprintf("  OR = %.2f, p = %.3g\n", ft_homology$estimate, ft_homology$p.value))

################################################################################
# END OF INSTRUCTOR SCRIPT
################################################################################
