### Microbiome analysis.###
#use 128G ram
library(dada2)
library(data.table)
library(phyloseq)
library(vegan)
library(tidyverse)
library(rstatix)
library(ggpubr)
library(pheatmap)
library(patchwork)
library(RVAideMemoire)
library(ggtext)



#set silva data name
apis_silva_train <- "~/BIOL589/Final_project/Microbiome-Analysis/Data/silva/silva_nr99_v138.1_train_set.fa.gz"
apis_silva_sp_assignment <- "~/BIOL589/Final_project/Microbiome-Analysis/Data/silva/silva_species_assignment_v138.1.fa.gz"
#change path to directory containing data
path <- "~/BIOL589/Final_project/Microbiome-Analysis/Data/raw_data/apis/"
#set data directory as variable
directory <- "~/BIOL589/Final_project/Microbiome-Analysis/Data/"
#read in metadata 
md <- "~/BIOL589/Final_project/Microbiome-Analysis/Data/lauren_metadata.csv"
list.files(path)
list.files(directory)

# Output directories
output_dir <- file.path(directory, "Results")
table_dir  <- file.path(output_dir, "Tables")
plot_dir   <- file.path(output_dir, "Plots")

# Create directories if they do not already exist
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)


#extract forward and reverse PE filenames
fnFs <- sort(list.files(path, pattern="_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_1.fastq.gz"), `[`, 1)


# #inspect and print Read Quality
pdf(file.path(plot_dir, "Forward_Read_Quality.pdf"),
    width = 12,
    height = 8)

plotQualityProfile(fnFs[1:5])

dev.off()

pdf(file.path(plot_dir, "Reverse_Read_Quality.pdf"),
    width = 12,
    height = 8)

plotQualityProfile(fnRs[1:2])

dev.off()


#filter and trim
# Place filtered files in filtered/ subdirectory
filtFs <- file.path(directory, "filtered", paste0(sample.names, "_1.fastq.gz"))
filtRs <- file.path(directory, "filtered", paste0(sample.names, "_2.fastq.gz"))



#filtering command. We are using filtering parameters output by Figaro (amplicon len=253, primers = 19,20 bp respectively) (https://github.com/Zymo-Research/figaro#figaro)
# out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(171,141), #upped from both being 250 to 275F and 250R
#                      maxN=0, maxEE=c(1,1), truncQ=2, rm.phix=TRUE, trimLeft = c(19,20),
#                      compress=TRUE, multithread=TRUE) # On Windows set multithread=FALSE

out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, #upped from both being 250 to 275F and 250R
                     maxN=0, maxEE=c(1,1), truncQ=2, rm.phix=TRUE,
                     compress=TRUE, multithread=TRUE) # On Windows set multithread=FALSE


#check % of reads discarded
out = data.frame(out)
out$pct.discarded <- (1 - (out$reads.out/out$reads.in)) 
head(out)

#check error rates we increased our nbases parameter because the model did not fit well with default (nbases = 100,000,000 bases)
errF <- learnErrors(filtFs, multithread=TRUE) #forward
errR <- learnErrors(filtRs, multithread=TRUE) #reverse

#plot errors
pdf(
  file.path(plot_dir, "Forward_Error_Model.pdf"),
  width = 10,
  height = 8
)

plotErrors(errF, nominalQ = TRUE)

dev.off()

pdf(
  file.path(plot_dir, "Reverse_Error_Model.pdf"),
  width = 10,
  height = 8
)

plotErrors(errR, nominalQ = TRUE)

dev.off()


## De-replication
#This step will combine identical sequencing reads into unique sequences with a corresponding abundance - this eliminates redundant comparisons
derepFs <- derepFastq(filtFs, verbose=TRUE)
derepRs <- derepFastq(filtRs, verbose=TRUE)
# Name the derep-class objects by the sample names
names(derepFs) <- sample.names
names(derepRs) <- sample.names





## Sample Inference
dadaFs <- dada(derepFs, err=errF, multithread=TRUE)
dadaRs <- dada(derepRs, err=errR, multithread=TRUE)



#inspect
dadaFs[[1]]
dadaRs[[1]]



## Merge your paired reads
mergers <- mergePairs(dadaFs, derepFs, dadaRs, derepRs, minOverlap = 4, verbose=TRUE)
# Inspect the merger data.frame from the first sample
head(mergers[[1]])

#sequence table construction

seqtab <- makeSequenceTable(mergers) #fwd only
#seqtab_r <- makeSequenceTable(dadaRs) #reverse

#this is to make sure that my two datasets aren't in a different orientation


dim(seqtab)
#dim(seqtab_r)

# Inspect distribution of sequence lengths
table(nchar(getSequences(seqtab)))
#table(nchar(getSequences(seqtab_r)))


## Remove chimeras
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)

#test if seqs are the same orientation
#seqtab.nochim[1:22,] <- seqtab.nochim_r[1:22,]

sum(seqtab.nochim)/sum(seqtab) #check the frequenccy of chimeric vs nonchimeric sequences


#remove chimeras reverse
#seqtab.nochim_r <- removeBimeraDenovo(seqtab_r, method="consensus", multithread=TRUE, verbose=TRUE)
#dim(seqtab.nochim_r)

#sum(seqtab.nochim_r)/sum(seqtab_r) #check the frequenccy of chimeric vs nonchimeric sequences



## Track your reads through the pipeline
getN <- function(x) sum(getUniques(x))
track <- cbind(out[,1:2], sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))
# If processing a single sample, remove the sapply calls: e.g. replace sapply(dadaFs, getN) with getN(dadaFs)
colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
rownames(track) <- sample.names
head(track)
#write.csv(track, file = file.path(table_dir, "reads_through_pipeline.csv"), row.names = TRUE)


##assign taxonomy using silva database
taxa <- assignTaxonomy(seqtab.nochim, apis_silva_train, multithread=TRUE)#, tryRC = T) #if the version is different you may have to change the name here
taxa <- addSpecies(taxa, apis_silva_sp_assignment)

rownames(seqtab.nochim) <- gsub(".raw", "",
                                rownames(seqtab.nochim))
#inspect taxonomic assignment
taxa.print <- taxa # Removing sequence rownames for display only
rownames(taxa.print) <- NULL
head(taxa.print)


##### PHYLOSEQ #######
##create phyloseq object
library(phyloseq)

#create object
##We must create a sample table by taking the rows of our sequence table, and annotating them with metadata. 
#I had to get creative with this so that the sample IDs would match the metadata

#read in metadata (md file path)
lmd <- read.csv(md, header = T)
row.names(lmd) <- lmd$Sample
lmd <- lmd[,c(2:ncol(lmd))]
samdf <- lmd


d <- seqtab.nochim[which(rownames(data.frame(seqtab.nochim)) %in% row.names(lmd) ), ]

#trouble shoot
head(rownames(seqtab.nochim), 10)
head(rownames(lmd), 10)
tail(rownames(seqtab.nochim), 10)
tail(rownames(lmd), 10)

#mdsamdf<-  md[which(md$Sample %in% rownames(samdf)), ]

#samdf <- mdsamdf[match(rownames(samdf), mdsamdf$Sample),]
#rownames(samdf) <- samdf$Sample 
#samdf <- samdf[,-1]

ps <- phyloseq(otu_table(d, taxa_are_rows=FALSE), 
               sample_data(samdf), 
               tax_table(taxa))

ps

sample_data(ps)$Group <- factor(sample_data(ps)$Group, levels = c("Control", "Heat Stress", "Heat Shock"))
sample_data(ps)$Timepoint <- factor(sample_data(ps)$Timepoint, levels = c("D0", "D7", "D14"))
sample_data(ps)$Pollen <- factor(sample_data(ps)$Pollen, levels = c("No Pollen", "Pollen"))


######### OUTPUT DATA #######
# Extract abundance matrix from the phyloseq object
tax1 = as(tax_table(ps), "matrix")
# transpose if necessary
if(taxa_are_rows(ps)){tax1 <- t(tax1)}
# Coerce to data.frame
taxdf = as.data.frame(tax1)

# Extract abundance matrix from the phyloseq object
OTU1 = as(otu_table(ps), "matrix")
# transpose if necessary
if(taxa_are_rows(ps)){OTU1 <- t(OTU1)}
# Coerce to data.frame
OTUdf = as.data.frame(OTU1)

OTUdf <- as.data.frame(otu_table(ps))

#save phyloseq directly
saveRDS(
  ps,
  file = file.path(output_dir, "phyloseq_object.rds")
)
#reload ps with command below
#ps <- readRDS(file.path(output_dir, "phyloseq_object.rds"))

#save sequence tables for reproducibility
saveRDS(
  seqtab,
  file = file.path(output_dir, "sequence_table.rds")
)

saveRDS(
  seqtab.nochim,
  file = file.path(output_dir, "sequence_table_nochim.rds")
)

saveRDS(
  taxa,
  file = file.path(output_dir, "taxonomy_table.rds")
)

#write csv of phyloseq object so that I don't have to do all of the previous script every time
write.csv(
  OTUdf,
  file = file.path(table_dir, "otu_for_phyloseq_FIRST_RUN.csv"),
  quote = FALSE
)

write.csv(
  taxdf,
  file = file.path(table_dir, "tax_for_phyloseq_FIRST_RUN.csv"),
  quote = FALSE
)

write.csv(
  samdf,
  file = file.path(table_dir, "sample_data_for_phyloseq_FIRST_RUN.csv"),
  quote = FALSE
)

