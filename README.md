# Runx1 loss and the neutrophil response to LPS

Awss Mishal | BIOM 5350 Final Project

I reanalyzed public RNA sequencing data from mouse bone marrow neutrophils to ask whether Runx1 loss changes inflammatory gene expression under vehicle and whether it changes the fold response to LPS. The dataset contains 12 samples, with three samples in each genotype and treatment group. The data come from Bellissimo et al. and are available through [GEO accession GSE144481](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144481).

## Analysis
`run_analysis.R` checks that the count matrix and sample metadata match, filters genes with low counts, runs PCA for quality control, and fits a DESeq2 model with genotype, treatment, and their interaction. The script exports two differential expression tables and generates Figure 1.

## Inputs and software
Place both input files in `~/P00_Final_Project_Data/` in CoCalc:

1. `GSE144481_Gene_counts.txt.gz` contains the gene counts downloaded from GEO.
2. `sample_metadata.csv` maps each sample to its genotype and treatment.

I tested the analysis in CoCalc with R 4.5.2, DESeq2 1.50.2, and tidyverse 2.0.0.

## How to run

From a CoCalc terminal, clone the repository into your home folder and run the analysis:

```bash
cd ~
git clone https://github.com/Awssmishal/runx1_lps_analysis.git
cd runx1_lps_analysis
Rscript run_analysis.R
```

If you already cloned the repository, open that folder and run `Rscript run_analysis.R`. The script writes its output to `results/` inside that folder.

## Outputs

If you used the clone command above, the output files will appear in `~/runx1_lps_analysis/results/`. If you gave your clone a different name, look for `results/` inside that folder.

1. `Figure1.png` is the **display item of merit**. It shows DESeq2 normalized counts for *Tlr4*, *Tnf*, and *Il1b* for each sample, grouped by genotype and treatment.
2. `DESeq2_vehicle.csv` reports the Runx1 knockout versus control comparison under vehicle.
3. `DESeq2_interaction.csv` reports whether the fold response to LPS differs between genotypes.
4. `session_info.txt` records the R and package versions used for the analysis.
