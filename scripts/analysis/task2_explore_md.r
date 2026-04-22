#### Script header and instructions ####

# Exploring metadata retrieved automatically from recount3

# Replace all occurrences of "your_code_here" with your code.

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(recount3)

#### Read rse object created in task 1 ####

rse_senescence <- readRDS("data/task1/rse_senescence.rds")

#### Explore object metadata ####

# The `rse` object has its own metadata, accessible with:
metadata(rse_senescence)

# Use this to display the information needed to answer
# the relevant README questions.
metadata(rse_senescence)$recount3_version
metadata(rse_senescence)$annotation

#### Explore sample metadata ####

# You learned how to access sample metadata in task 1.
# Store it in a variable to make exploration easier.
sample_md <- colData(rse_senescence)

# Find and display RNA selection information.
table(sample_md$sra.library_selection)

# Find and display information about the aligner.
colnames(sample_md)

# Display the average percentage of mapped reads across samples.
mean(sample_md[, "recount_qc.star.%_mapped_reads_both"])
