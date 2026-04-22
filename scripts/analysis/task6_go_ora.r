#### Script header and instructions ####

# GO over-representation analysis

# Replace all occurrences of "your_code_here" with your code.

# Refer to the clusterProfiler vignette for more information

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(data.table)
library(clusterProfiler)
library(enrichplot)
library(org.Hs.eg.db)

#### Read DEG results ####

deg_irr_vs_proliferation <- readRDS(
  file = "data/task5/deg_irr_vs_proliferation.md"
)

#### Choosing DEG of interest ####

# First, choose which DEG sets to characterize.
# Here, we keep genes that are upregulated at least once
# and genes that are downregulated at least once.
deg_each_up <- deg_irr_vs_proliferation[regulation == "UP"]
deg_each_down <- deg_irr_vs_proliferation[regulation == "DOWN"]

#### Calling over-represented GO terms ####

# `enrichGO()` performs Fisher's exact test for each GO term
# using the selected genes and a background universe.
# Be careful to use the correct gene identifier convention.
ego_up <- enrichGO(
  gene = unique(deg_each_up$gene_name),
  universe = unique(deg_irr_vs_proliferation$gene_name),
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "ALL"
)
ego_down <- enrichGO(
  gene = unique(deg_each_down$gene_name),
  universe = unique(deg_irr_vs_proliferation$gene_name),
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "ALL"
)

#### Simplifying the returned GO terms ####

# `enrichGO()` can return many semantically redundant GO terms.
# Simplify the list to keep representative terms, then
# cluster terms by semantic similarity.
ego_up_simplified <- simplify(
    ego_up,
    cutoff = 0.7,
    by = "p.adjust",
    select_fun = min
)
ego_up_simplified <- pairwise_termsim(ego_up_simplified)

ego_down_simplified <- simplify(
    ego_down,
    cutoff = 0.7,
    by = "p.adjust",
    select_fun = min
)
ego_down_simplified <- pairwise_termsim(ego_down_simplified)

#### GO term visualization ####

# `clusterProfiler` and `enrichplot` provide several ways to
# visualize GO ORA results.
# Use the vignette to choose relevant plots and support
# biological interpretation.

dotplot(ego_up_simplified, showCategory=30)
dotplot(ego_up_simplified, showCategory=30)

treeplot(ego_up_simplified, showCategory=30)
treeplot(ego_down_simplified, showCategory=30)
