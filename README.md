# Purpose: These code modules are to compare microbiome diversity while utilizing an HPC through SLURM. 
## Microbial community taxonomic analysis
1. It performs quality trimming, de-replication, merging, and assigns taxonomy using the SILVA2 small subunit ribosomal RNA database using DADA25.
2. This code is written to trim bases with quality < 20 from the 3' and 5' ends, and reads shorter than 100 bp after the first round of trimming.
3. Counts associated with amplicon sequence variants (ASVs) are identified by DADA2 and normalized using the variance-stabilizing transformation (VST).
4. Finally, all file sets are merged into CSV files.
## 2-Microbial community Alpha and Beta diversity code
1. Microbial community analysis is conducted using the phyloseq package. 
2. Differential abundance of microbial taxa is measured using two methods:
    
- By independently comparing all major factors (i.e. no interaction effect) using ANCOM-BC2 at the species level7 using raw ASV counts and Benjamini-Hochberg (BH) corrections for multiple testing.
- By comparing normalized abundance using the likelihood ratio test implemented in DESeq28. 

4. Differences in alpha diversity are measured using three-way analysis of variance (ANOVA), measuring the effect of treatment (3 variables), feed (yes, no), and time ( 3 variables) and their interactions. 
5. Beta diversity statistical differences between treatment groups is measured using three-way permutational analysis of variance (PERMANOVA) using the “adonis2” function via the VEGAN package.
# Setup: 
## Confirm and load in R and packages
R Studio, at least Version 2025.05.1+513

- library(dada2)
- library(data.table)
- library(phyloseq)
- library(vegan)
- library(tidyverse)
- library(ggpubr)
- library(pheatmap)
- library(patchwork)
- library(DESeq2)
- library(rstatix)
- library(RVAideMemoire)
- library(pairwiseAdonis)
- library(ggtext)

For loading these libraries, Kamiak HPC BIOL589 class can use conda.env/micro.r45 for the first script and will need to custom-make a separate conda environment for the second script
## Code File Names

- microbiome_tax_assign.R
- run_micro_tax_128G.slurm
- microbiome_graphs_assign.R
- run_micro_graphs_128G.slurm
## Data Files to load
janae.becher/BIOL589/Final_project/Microbiome-Analysis/Data

## In all code files, confirm file directories are set correctly
## SLURM requirements
1 node, mem-128G, no core requirements
# Running MICROBIOME TAX ASSIGN
# Input: 

- raw fastq.gz files from sequencing output generator, both forward and reverse: forward =LJ*.raw_1.fastq.gz, reverse=LJ*.raw_2.fastq.gz
- apis melifera microbiome silva files: silva_nr99_v138.1_train_set.fa.gz, silva_species_assignment_v138.1.fa.gz
- metadata file from experiment: lauren_metadata.csv
# Usage: 
1. Test microbiome_tax_assign.R on local R server and then again on SLURM
2. Open individual R code with 1 forward and reverse sequence and test them for adjustments before using SLURM
3. Open run_micro_tax_128G.slurm and edit to only run the single sequence to test SLURM capabilities and then run
# Output: 

- trimmed, de-replicated and filtered reads; trimmed, tax assigned, and merged reads with metadata
- folders: filtered, Results, Results/Tables, Results/Plots
- fast.qz files: filtered/filtered*.fast.qz
- rds files: Results/phyloseq_object.rds, Results/sequence_table_nochim.rds, Results/sequence_table.rds, Results/taxonomy_table.rds
- csv files: Tables/otu_for_phyloseq_FIRST_RUN.csv, Tables/sample_data_for_phyloseq_FIRST_RUN.csv, Tables/tax_for_phyloseq_FIRST_RUN.csv
- Pdf: Plots/Forward_Error_Model.pdf, Plots/Reverse_Error_Model.pdf, Plots/Forward_Read_Quality.pdf, Plots/Reverse_Read_Quality.pdf
# Running MICROBIOME GRAPHS ASSIGN
# Input: 
- raw fastq.gz files from sequencing output generator
- csv metadata files from experiment
# # Usage:
1. Test microbiome_graphs_assign.R on local R server and then again on SLURM
2. Open individual R code with 1 graph and test them for adjustments before using SLURM
3. Open run_micro_graphs_128G.slurm and edit to only run the single sequence to test SLURM capabilities and then run
# Output:

- anova, permanova, tukeys, shannon diversity alpha diversity, beta diversity, species abundance, differential abundance, relative abundance
- csv files: alpha_diversity_estimates.csv, shannon_ANOVA_manuscript.csv, 
- simpson_ANOVA_manuscript.csv, beta_div_PERMANOVA_Manuscript.csv, species_abundance_values_bee.csv, Differential_Abundance_Results_table.csv, diff_abun_ANOVA_p.adj.csv, diff_abun_BIF_ASTEROIDES_TUKEY.csv, diff_abun_BOM_INTESTINI_TUKEY.csv
- pdf files: relative_abundance.pdf, rel_abun_top_tax_updated.pdf, bee_microbiome_manuscript.pdf", bee_microbiome_manuscript.png", bee_microbiome_manuscript.tiff, heatmap_DA.pdf, beta_diversity.pdf, alpha_diversity.pdf
