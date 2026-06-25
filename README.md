# Epigenetic Clocks from ONT Data: Array-Based and Native Models

This repository contains the analytical pipelines and code for evaluating and training epigenetic clocks using Oxford Nanopore Technologies (ONT) sequencing data. The project investigates both the adaptation of established array-based clocks to ONT data and the development of native ONT epigenetic clocks leveraging multimodal methylation data (5mC and 5hmC).

## Project Overview

1. **Evaluation of Array-Based Clocks:** Assessing established epigenetic clocks (Hannum, Horvath pan-tissue, Levine, Shireby) on ONT data by mapping target CpG loci to standard Illumina arrays (HM27, HM450, EPIC). We evaluate smoothing and imputation (Mean, kNN) strategies stratified by Alcohol Use Disorder (AUD) status.
2. **ONT Native Clocks:** Training continuous and logistic epigenetic clocks directly on ONT data. This includes:
* **Site-level clocks:** Coverage filtering and Elastic Net regression.
* **Tile-level clocks:** Aggregating data into 10 kb and 100 kb genomic tiles (coverage-weighted vs. site-averaged).
* **Group Elastic Net:** Simultaneously leveraging 5mC and 5hmC modalities.
* **Epigenetic Age Acceleration (EAA):** Testing the main effects of AUD status and biological sex on aging.



## Methylation Metrics Calculated

The native pipeline extracts and calculates several epigenetic modalities based on unmodified cytosine ($C$), 5-methylcytosine ($5mC$), and 5-hydroxymethylcytosine ($5hmC$):

**Standard Proportions:**

* Total modified cytosine: $5modC = 5mC + 5hmC$
* 5mC proportion: $5mC_{prop} = \frac{5mC}{C + 5mC + 5hmC}$
* 5hmC proportion: $5hmC_{prop} = \frac{5hmC}{C + 5mC + 5hmC}$

**Flux Metrics:**

* 5mC flux (relative to unmodified): $5mC_{flux} = \frac{5mC}{C + 5mC}$
* 5hmC flux (transition state): $5hmC_{flux} = \frac{5hmC}{5mC + 5hmC}$

## Prerequisites and Dependencies

* **R Packages:** `dnaMethyAge` (v0.2.0), `VIM` (v7.0.0), `glmnet` (v4.1.8), `grpnet` (v1.1)
* **Environment:** `conda`, `snakemake`

---

## How to Run the Pipeline

The repository is divided into two main sub-projects.

First, set up the conda environment:

`conda env create -f environment.yml`

### Part 1: Array-Based Clocks

This pipeline maps ONT CpG data to Illumina manifests and evaluates established clocks using smoothing and kNN/Mean imputation strategies.

1. Open RStudio (or your preferred R environment).
2. Set your working directory to the array-based clock folder:

```bash
cd /N/project/ICMH/Projects/project_clock/01_other_clocks/

```


3. Execute the R scripts in sequential order:
* `00_...R`
* `01_...R`
* `02_...R`


### Part 2: ONT Native Clocks Sub-Project

This pipeline constructs feature matrices (site-level and tile-level), trains the Elastic Net / Group Elastic Net models using nested leave-one-out cross-validation (LOOCV), and calculates Epigenetic Age Acceleration (EAA).

1. Navigate to the project root directory:
```bash
cd /N/project/ICMH/Projects/project_clock

```


2. Load the Conda module and activate the project environment:
```bash
module load conda
conda activate envs/clock

```


3. Execute the Snakemake workflow (replace `"..."` with your specific cluster profile if applicable):
```bash
snakemake --workflow-profile="..."

```



### Results & Outputs

Once the Snakemake workflow completes, all generated data and models will be populated in their respective directories.

* To view the final visualization of the results—including chronological vs. predicted age correlations (Pearson's $r$) and EAA linear regression outputs—navigate to the `99_main_figs` directory.
