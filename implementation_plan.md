# Implementation Plan

## Question and data

I wanted to determine whether Runx1 loss changes inflammatory gene expression in mouse bone marrow neutrophils under vehicle and whether it changes the fold response to LPS. As an undergraduate in  the Speck lab, much of my work is on the progenitor cells that differentiate into neutrophils and it can be easy to lose scope of what happens with neutrophils, so this project will help me bring the focus back to neutrophils.  I chose the public dataset GSE144481 because it includes both genotypes under both treatments, with three samples per group. I used the deposited gene count matrix and created a sample metadata file linking each count column to its genotype and treatment.

## Input checks and filtering

Before fitting the model, I confirmed that the sample IDs matched the count columns in order and that the counts were finite, nonnegative integers. I kept genes with at least 10 raw counts in at least three samples. Three samples make up one group, so this cutoff allows a gene expressed mainly in one group to pass. The filter retained 13,031 of 37,310 genes. I used PCA to inspect sample clustering before interpreting the model results. The PCA results were slightly surprising.

## Model and comparisons

I fit a DESeq2 model with genotype, treatment, and their interaction using `~ genotype + treatment + genotype:treatment`. I set Control and Vehicle as the reference levels so the genotype coefficient compares Runx1 knockout with control under vehicle. I used the interaction coefficient to test whether the LPS fold change differs between genotypes. These comparisons let me distinguish a difference already present under vehicle from a difference in the response to LPS.

## Outputs and verification

I chose Tlr4, Tnf, and Il1b for Figure 1 and plotted normalized counts for each sample so that the variation within each group would be visible. I exported both DESeq2 result tables and saved the software versions. To check reproducibility, I ran `Rscript run_analysis.R` from a GitHub clone in CoCalc. The run regenerated Figure 1, both result tables, and the session information file. The estimates for all three figure genes matched my earlier run to the displayed precision.

I used AI to help refine the workflow and help me work through the steps that I set to work in an organized manner, troubleshoot code if anything did not work, and design checks. I ran the analysis and verified the outputs in CoCalc. The accompanying chat history records that assistance.
