### Final-project
## Purpose: These code modules are to compare microbiome diversity while utilizing an HPC through SLURM. 
# 1-Microbial community analysis code
#a) It performs quality trimming, de-replication, merging, and assigns taxonomy using the SILVA2 small subunit ribosomal RNA database using DADA25.
#b) This code is written to trim bases with quality < 20 from the 3' and 5' ends, and reads shorter than 100 bp after the first round of trimming.
#a)Counts associated with amplicon sequence variants (ASVs) are identified by DADA2 and normalized using the variance-stabilizing transformation (VST).
# 2-Merging all taxon files
#This code merges all files into one CSV for use in a seperate R script.
# 3-Microbial community Alpha and Beta diversity code
#b) Microbial community analysis is conducted using the phyloseq package. 
#c) Differential abundance of microbial taxa is measured using two methods: 
    #1) By independently comparing all major factors (i.e. no interaction effect) using ANCOM-BC2 at the species level7 using raw ASV counts and Benjamini-Hochberg (BH) corrections for multiple testing.
    #2) By comparing normalized abundance using the likelihood ratio test implemented in DESeq28. 
#d) Differences in alpha diversity are measured using three-way analysis of variance (ANOVA), measuring the effect of treatment (3 variables), feed (yes, no), and time ( 3 variables) and their interactions. 
#e) Beta diversity statistical differences between treatment groups is measured using three-way permutational analysis of variance (PERMANOVA) using the “adonis2” function via the VEGAN package.


## Setup: 
#Confirm and load in R and packages
#R Studio (Posit team (2025) Version 2025.05.1+513)
#-library(dada2)
#-library(data.table)
#-library(phyloseq)
#-library(vegan)
#-library(tidyverse)
#-library(ggpubr)
#-library(pheatmap)
#-library(patchwork)
#-library(DESeq2)
#-library(rstatix)
#-library(RVAideMemoire)
#-library(pairwiseAdonis)
#-library(ggtext)
# These three codes are meant to utilize a High Performance Computing System and run through SLURM
# SLURM requirements
#place holder for SLURM requirements, including nodes, GPU, etc
# 
# In code, confirm file directories are set correctly
## Input: 
# raw fastq.gz files from sequencing output generator and csv metadata files from experiment
## Usage: 
# 1)Test all code files for single use only, just on R and then again on SLURM
#a) Open individual R codes with 1 forward and reverse sequence and test them for adjustments before using SLURM
#b) Open SLURM.Microbial_community_analysis_code.md and edit to only run the single sequence to test SLURM capabilities and then run
# 2) Set up SLURM to run all desired sequences
#a) Open SLURM.Microbial_community_analysis_code.md and edit to run all desired sequences and then submit to SLURM
#b) Open SLURM.Merging_all_taxon_files.md and edit to run all desired sequences and then submit to SLURM
#c) Open SLURM.Microbial_Alpha_and_Beta_diversity.md and edit to run all desired sequences and then submit to SLURM 
## Output: 
#csv files: reads_through_pipeline.csv, tu_for_phyloseq_FIRST_RUN.csv, "tax_for_phyloseq_FIRST_RUN.csv, 
#sample_data_for_phyloseq_FIRST_RUN.csv, alpha_diversity_estimates.csv, shannon_ANOVA_manuscript.csv, 
#simpson_ANOVA_manuscript.csv, beta_div_PERMANOVA_Manuscript.csv, species_abundance_values_bee.csv, 
#Differential_Abundance_Results_table.csv, diff_abun_ANOVA_p.adj.csv, diff_abun_BIF_ASTEROIDES_TUKEY.csv,
#diff_abun_BOM_INTESTINI_TUKEY.csv, relative_abundance.pdf, rel_abun_top_tax_updated.pdf, bee_microbiome_manuscript.pdf",
#bee_microbiome_manuscript.png", bee_microbiome_manuscript.tiff, heatmap_DA.pdf, beta_diversity.pdf, alpha_diversity.pdf,
# Tips

# Make your README easy for a stranger to read and understand (minimize jargon). 
# Use markdown headings, code blocks, and lists to make the README easy to scan. Make sure your Markdown renders correctly on GitHub.
# Use comment lines within scripts to provide clarity and guidance for a new user (or for future you).
