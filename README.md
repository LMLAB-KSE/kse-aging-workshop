# KSE - Bioinformatics & Ageing Workshop

## Introduction
The goal of this workshop is to conduct bulk RNA-seq, single-cell RNA-seq and downstream analyses on datasets related to cellular senescence and ageing.

## Learning Objectives
- TODO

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

