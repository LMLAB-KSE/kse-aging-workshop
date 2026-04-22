#### Script header and instructions ####

# cisTarget enrichment analysis

# Replace all occurrences of "your_code_here" with your code.

# Refer to the RcisTarget vignette for more information

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(data.table)
library(RcisTarget)
library(doParallel)
library(DT)

#### Read DEG results ####

deg_irr_vs_proliferation <- readRDS(
  file = "data/task5/deg_irr_vs_proliferation.md"
)

#### Choosing DEG of interest ####

# First, choose which DEG sets to characterize.
# Here, we keep genes upregulated at least once
# and genes downregulated at least once.
deg_each_up <- deg_irr_vs_proliferation[regulation == "UP"]
deg_each_down <- deg_irr_vs_proliferation[regulation == "DOWN"]

#### Preparing motifsRankings and annotations ####

# Import motif rankings from the feather file you downloaded.
motifRankings <- importRankings(
    "data/task6/hg38_500bp_up_100bp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather"
)

# Import motif annotations.
data(motifAnnotations_hgnc)
motifAnnotations[199:202,]

gene_ids <- unique(strip_ver(top_up$ensembl_id))
univ_ids <- unique(strip_ver(deg_senescence$ensembl_id))

#### Preparing geneList and running RcisTarget ####

# `cisTarget()` takes a list of gene vectors as input.
# Ensure gene names are consistent with
# the `cisTarget` annotation database.
cistarget_gene_lists <- list(
  up = unique(deg_each_up$gene_name),
  down = unique(deg_each_down$gene_name)
)

# Check how many DEGs are present in the cisTarget database.
table(cistarget_gene_lists$up %in% colnames(motifRankings))
table(cistarget_gene_lists$down %in% colnames(motifRankings))

# Since fewer than 80% are present, filter the lists accordingly.
cistarget_gene_lists <- lapply(
    cistarget_gene_lists,
    function(gene_list) {
        gene_list[gene_list %in% colnames(motifRankings)]
    }
)

# Check that all filtered DEGs are now present in the cisTarget database.
table(cistarget_gene_lists$up %in% colnames(motifRankings))
table(cistarget_gene_lists$down %in% colnames(motifRankings))

# Run cisTarget enrichment.
motif_enriched <- cisTarget(
  cistarget_gene_lists,
  motifRankings,
  motifAnnot=motifAnnotations,
  nesThreshold=2.5,
  geneErnMethod="aprox",
  nCores=8
)

#### Exploring and interpreting the results ####

# Access enriched motifs and associated TFs
# through the interactive output table.
# Use this table to answer the requested questions.
showLogo(motif_enriched)
