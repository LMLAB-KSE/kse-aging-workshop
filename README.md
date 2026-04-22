# KSE - Bioinformatics & Ageing Workshop

## Introduction
The goal of this workshop is to conduct bulk RNA-seq, single-cell RNA-seq and downstream analyses on datasets related to cellular senescence and ageing.

## Learning Objectives
- Load and inspect bulk RNA-seq count and metadata tables in R.
- Build and filter a `DESeq2` dataset for cross-study differential expression analysis.
- Apply variance-stabilizing transformation and assess batch effects with PCA.
- Perform simple batch correction for visualisation and compare pre- vs post-correction structure.
- Identify differentially expressed genes across senescence and quiescence substates.
- Visualise DEG patterns with volcano plots, UpSet plots, Venn diagrams, and overlap heatmaps.
- Test DEG-set overlap statistically with Fisher's exact test.
- Run functional enrichment analyses with GO, KEGG, and MSigDB gene sets.
- Interpret results across shared core signatures and substate-specific signatures.

## Environment setup

This assignment uses **R** with reproducible dependencies via `renv`. It assumes a Unix-like environment (macOS / Linux / WSL). It should also work on Windows, but please contact me if you encounter any issues.

- [ ] Make sure R (>= 4.5) is installed
- [ ] Open the project from its root:
  - RStudio users: open `ageing_workshop.Rproj`
  - VS Code users: open the repository folder
- [ ] Restore the environment:
```bash
bash scripts/setup.sh
```

Notes: 
- Installing all required **R** packages might take several minutes, depending on your system.
- If you use R from VS Code, do not forget to install the corresponding R extension and follow its setup instructions.

## Dowloading data

Bulk RNA-seq data and metadata required for this workshop can be downloaded from figshare [here](https://figshare.com/articles/dataset/KSE_-_Bioinformatics_Ageing_Workshop/32076645). Download the three files and save them in the folder `data/bulk/`.

## Running the analysis

The bulk RNA-seq workflow lives in `scripts/analysis/`:

- `student_script.r`: a guided version with `TODO` blocks for you to complete.
- `instructor_script.r`: a worked version containing one complete implementation.

You can use these files in whichever way helps you learn best:

- If you want to practice coding from scratch, start from `student_script.r` and fill in each section yourself.
- If you prefer a mixed approach, try implementing a section first and then compare your solution against `instructor_script.r`.
- If you get stuck, use the instructor script as reference code and continue from there rather than blocking on one step.

You do not need to work in only one mode for the whole workshop. It is completely fine to switch back and forth between writing your own code and reusing existing code depending on the section and your confidence level.
