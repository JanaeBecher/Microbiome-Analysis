### Lauren Microbiome analysis.###
#use 16 cores, and 32 ram (maybe use more cores?)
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
library(pairwiseAdonis)
library(DESeq2)



#set silva data name
apis_silva_train <- "~/BIOL589/Final_project/Data/silva/silva_nr99_v138.1_train_set.fa.gz"
apis_silva_sp_assignment <- "~/BIOL589/Final_project/Data/silva/silva_species_assignment_v138.1.fa.gz"
#change path to directory containing data
path <- "~/BIOL589/Final_project/Data/raw_data/apis"
#set data directory as variable
directory <- "~/BIOL589/Final_project/Data"
list.files(path)
list.files(directory)


#extract forward and reverse PE filenames
fnFs <- sort(list.files(path, pattern="_1.fastq.gz", full.names = TRUE))
fnRs <- sort(list.files(path, pattern="_2.fastq.gz", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_1.fastq.gz"), `[`, 1)



# #filter and trim
# # Place filtered files in filtered/ subdirectory
# filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
# filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))
# 
# filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
# filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))


# #inspect Read Quality
# plotQualityProfile(fnFs[1:5]) #this will show the first 2 samples, you can change these numbers to look at different samples
# plotQualityProfile(fnRs[1:2]) #reverse reads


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
plotErrors(errF, nominalQ=TRUE)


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
#write.csv(track, file = "tables/reads_through_pipeline.csv")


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

#read in metadata 
md <- "~/BIOL589/Final_project/Data/lauren_metadata.csv"
lmd <- read.csv(md, header = T)
row.names(lmd) <- lmd$Sample
lmd <- lmd[,c(2:ncol(lmd))]
samdf <- lmd

##### ERROR #######
#might be becuase pollen data got added into taxa data. needed to be done seperately???
#try again and only run the 54 data sets of LJ data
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


#this writes out the phyloseq object so that I don't have to do all of the previous script every time
write.csv(OTUdf, file = "otu_for_phyloseq_FIRST_RUN.csv", quote = F)
write.csv(taxdf, file = "tax_for_phyloseq_FIRST_RUN.csv", quote = F)
write.csv(samdf, file = "sample_data_for_phyloseq_FIRST_RUN.csv", quote = F)


