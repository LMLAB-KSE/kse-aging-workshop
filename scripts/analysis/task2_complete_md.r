#### Script header and instructions ####

# Completing missing metadata manually

# Replace all occurrences of "your_code_here" with your code.

# Run all code sequentially
# (both your code and the code already given).

#### Load libraries ####

library(recount3)

#### Read rse object created in task 1 ####

rse_senescence <- readRDS("data/task1/rse_senescence.rds")

#### Try to fetch more metadata with recount3 ####

# For some projects, recount3 can fetch more metadata automatically
# from SRA with `expand_sra_attributes()`.

# Run this function and overwrite the current `rse` object.
rse_senescence <- expand_sra_attributes(rse_senescence)

# The updated `rse` object now has more metadata columns.

# Show that we obtained cell-type information.
table(colData(rse_senescence)[, "sra_attribute.cell_type"])

# We are still missing senescence status and treatment information.

#### Fetch more metadata manually ####

# Read `data/task2/E-MTAB-5403.sdrf.txt` as a data frame.
ebi_md_senescence <- read.table(
  "data/task2/E-MTAB-5403.sdrf.txt",
  header = TRUE,
  sep = "\t"
)

# Display the column names of this data frame.
colnames(ebi_md_senescence)

# Show that the table contains irradiation information.
table(ebi_md_senescence$Factor.Value.irradiate.)

# The irradiation information is stored as particularly messy text.

# Create a new text column called `"irr_info"` in `ebi_md_senescence`.
# It should be cleaner and take the following values:
#    "Quiescent", "Proliferating", "Post_IR_4", "Post_IR_10", "Post_IR_20"
ebi_md_senescence$irr_info <- ifelse(
    ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 20",
    "Post_IR_20",
    ifelse(
        ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 10",
        "Post_IR_10",
        ifelse(
            ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 4",
            "Post_IR_4",
            ifelse(
                ebi_md_senescence$Factor.Value.irradiate. == "Proliferation",
                "Proliferating",
                "Quiescent"
            )
        )
    )
)

# Create a new numeric column called `irr_day` in `ebi_md_senescence`.
# It should contain days after irradiation as follows:
#    - Use 20.0, 10.0, or 4.0 when relevant.
#    - Use 0.0 if the sample is labeled as "Proliferation".
#    - Use `NA` if the sample is labeled as "Quiescence".
ebi_md_senescence$irr_day <- ifelse(
    ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 20",
    20.0,
    ifelse(
        ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 10",
        10.0,
        ifelse(
            ebi_md_senescence$Factor.Value.irradiate. == "Irradiation, day 4",
            4.0,
            ifelse(
                ebi_md_senescence$Factor.Value.irradiate. == "Proliferation",
                0.0,
                NA
            )
        )
    )
)

#### Add extra metadata to rse object ####

# The goal is to add irradiation information from `ebi_md_senescence`
# to the sample metadata of `rse_senescence`.
# The two tables are probably not ordered the same way, so we need
# to match samples explicitly. There are many valid approaches.
# Here, we follow a fixed approach so everyone gets the same final data.

# Display a sample metadata column that contains sample IDs.
colData(rse_senescence)$sra_attribute.Alias

# Find a column in `ebi_md_senescence` with similar information.
ebi_md_senescence$Source.Name

# We can observe two things:
#      - The two columns are similar but not exactly identical.
#      - `ebi_md_senescence` has twice as many rows as samples,
#        probably because of paired-end sequencing.
# We need to clean this before matching.

# Select only the three columns we want to keep in `ebi_md_senescence`.
ebi_md_senescence <- ebi_md_senescence[
    ,
    c("Source.Name", "irr_info", "irr_day")
]

# Keep unique rows only, to recover the correct number of samples.
ebi_md_senescence <- unique(ebi_md_senescence)

# Modify `"Source.Name"` to match sample IDs in
# `colData(rse_senescence)$sra_attribute.Alias`.
ebi_md_senescence$Source.Name <- paste0(
    "E-MTAB-5403:",
    ebi_md_senescence$Source.Name
)

# Check that sample IDs are identical when sorted.
identical(
    sort(ebi_md_senescence$Source.Name),
    sort(colData(rse_senescence)$sra_attribute.Alias)
)

# They are not ordered the same way yet.
identical(
    ebi_md_senescence$Source.Name,
    colData(rse_senescence)$sra_attribute.Alias
)

# Reorder `ebi_md_senescence` to match the order in the `rse`.
ebi_md_senescence <- ebi_md_senescence[
    match(
        colData(rse_senescence)$sra_attribute.Alias,
        ebi_md_senescence$Source.Name
    ),
]

# Check that they now have the same order.
identical(
    ebi_md_senescence$Source.Name,
    colData(rse_senescence)$sra_attribute.Alias
)

# Add the two irradiation columns to `rse` sample metadata.
colData(rse_senescence)$irr_info <- ebi_md_senescence$irr_info
colData(rse_senescence)$irr_day <- ebi_md_senescence$irr_day

#### Save the rse object for later use ####

# If the object were very large, we could overwrite the one saved at
# the end of task 1. Here, to avoid confusion, we save it under a different
# name in a different folder.
saveRDS(rse_senescence, file = "data/task2/rse_senescence_with_irr.rds")
