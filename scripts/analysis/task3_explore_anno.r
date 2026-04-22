#### Script header and instructions ####

# Exploring gene annotations retrieved automatically from recount3

# Replace all occurrences of "your_code_here" with your code.

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(recount3)

#### Read rse object created in task 2 ####

rse_senescence <- readRDS("data/task2/rse_senescence_with_irr.rds")

#### Explore gene annotations ####

# Store gene annotation in a new variable
# to facilitate exploration.
gene_anno <- rowRanges(rse_senescence)

# This new variable is a `GRanges` object.
# Display the help page for `GRanges` to learn more
# and to see how to access information from it.
?GRanges

# Display the number of genes returned by default by recount3.
length(gene_anno)

# Display the top 5 gene names to inspect the default naming convention.
head(names(gene_anno))

# Display the start and end genomic coordinates of "ENSG00000224496.7".
ranges(gene_anno)["ENSG00000224496.7", ]

# Check whether this gene has an HGNC symbol (i.e., a gene symbol)
# and display it.
gene_anno["ENSG00000224496.7", ]$gene_name

# Check the distribution of the most represented gene types.
head(sort(table(gene_anno$gene_type), decreasing = TRUE), 3)
