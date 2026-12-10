### Lauren Microbiome analysis.


library(data.table)
library(vegan)
library(tidyverse)
library(pheatmap)
library(patchwork)
library(DESeq2)
library(RVAideMemoire)
library(ggtext)
library(phyloseq)
library(pairwiseAdonis)

======================================================
  # Output directories
  # ======================================================
output_dir  <- "/mnt/md0/lauren_microbiome/Results"
fig_dir     <- file.path(output_dir, "Figures")
table_dir   <- file.path(output_dir, "Tables")

# Create directories if they don't exist
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

# Optional subfolders
#dir.create(file.path(table_dir, "original_analysis"),
#           recursive = TRUE,
 #          showWarnings = FALSE)

#change path to directory containing data
path <- "~/BIOL589/Final_project/Data"
list.files(path)



######### READ IN FILES ##########
#point to data
otu.file = "~/Results/Tables/otu_for_phyloseq_FIRST_RUN.csv"
tax.file = "~/Results/Tables/tax_for_phyloseq_FIRST_RUN.csv"
sam.file = "~/Results/Tables/sample_data_for_phyloseq_FIRST_RUN.csv"

#make OTUs formatted for phyloseq final form must be numeric matrix
otu_file <- fread(otu.file, header = T)
otu_test <- data.frame(t(otu_file))
colnames(otu_test) <- otu_test[1,]
otu_test <- otu_test[2:nrow(otu_test), ]
otu_test <- lapply(otu_test, as.numeric)
otu_test <- data.frame(otu_test)
otumat <- as.matrix(otu_test)
rownames(otumat) <- paste0("OTU", 1:nrow(otumat))
colnames(otumat) <- paste0(colnames(otu_test))
otumat

#create taxonomy table final form must be matrix with each taxa corresponding with the OTU matrix
tax_test <- fread(tax.file, header = T)
tax_test <- tax_test[,2:ncol(tax_test)]
taxmat <- as.matrix(tax_test)
rownames(taxmat) <- rownames(otumat)
colnames(taxmat) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
taxmat

#create phyloseq object
class(otumat)
class(taxmat)
OTU = otu_table(otumat, taxa_are_rows = TRUE)
TAX = tax_table(taxmat)
OTU
TAX
ps= phyloseq(OTU, TAX)
ps
sample_names(ps)

#make metadata
sam_test <- fread(sam.file, header = T)
samdf <- data.frame(sam_test[,2:ncol(sam_test)])
rownames(samdf) <- sam_test$V1
samdf$Group <- factor(samdf$Group, levels = c("Control", "Heat Stress", "Heat Shock"))
samdf$Timepoint <- factor(samdf$Timepoint, levels = c("D0", "D7", "D14"))

sampledata = sample_data(data.frame(samdf, row.names = sample_names(ps), stringsAsFactors = F))
sampledata

#make final phyloseq object
ps <- merge_phyloseq(ps, sampledata)
ps


##### normalize using deseq2 ######
#normalize data
dds = phyloseq_to_deseq2(ps, ~Group * Timepoint * Pollen,)
# Make a copy of your phyloseq object, which you will then modify with VST values
physeqvsd = ps
dds <- DESeq(dds)
vsd = getVarianceStabilizedData(dds)
otu_table(physeqvsd) <- otu_table(vsd, taxa_are_rows = TRUE)
#distance(physeqvsd, ...)
physeq2 = transform_sample_counts(physeqvsd, round)


########## Alpha Diversity ######
#alpha diversity
#I read that you can ignore the singletons warning I get from running this command here: https://github.com/benjjneb/dada2/issues/214
alpha_gt <- plot_richness(physeq2, x="Timepoint", measures=c("Shannon", "Simpson"), color="Group", shape = "Pollen") #change the x and color mapping to whatever it is in your data you'd like to look at


#alpha diveristy to make boxplots
data.alpha <- estimate_richness(physeq2, measures = c("Observed", "Chao1", "ACE", "Shannon", "Simpson", "InvSimpson"))
#write.csv(data.alpha, file = "tables/alpha_diversity_estimates.csv")
shannon <- data.alpha[,"Shannon"]
shannon_div <- data.frame(row.names = rownames(data.alpha), shannon, samdf$Group, samdf$Timepoint, samdf$Pollen)
colnames(shannon_div) <- c("Shannon", "Group","Timepoint", "Pollen")
#relevel the KO and WT
#shannon_div$Genotype = factor(shannon_div$Genotype, levels = c("WT", "KO"))


#alpha diveristy to make boxplots
simpson <- data.alpha[,"Simpson"]
simpson_div <- data.frame(row.names = rownames(data.alpha), simpson, samdf$Group, samdf$Timepoint, samdf$Pollen)
colnames(simpson_div) <- c("Simpson", "Group","Timepoint", "Pollen")

#plot boxes
b <- ggboxplot(shannon_div, x="Timepoint",y="Shannon", fill="Group", shape= "Pollen", add = "dotplot",palette =c("#00AFBB", "gold", "#FC4E07")) 
alpha_plot <- b + ggtitle("Alpha Diversity: Shannon") + ylab("Shannon Diversity Index") + theme(text = element_text(size = 12), legend.position = "right")

#plot boxes
b_s <- ggboxplot(simpson_div, x="Timepoint",y="Simpson", fill="Group", shape= "Pollen", add = "jitter",palette =c("#00AFBB", "gold", "#FC4E07")) +
  geom_jitter()
alpha_plot_simp <- b_s + ggtitle("Alpha Diversity: Simpson") + ylab("Simpson Diversity Index") + theme(text = element_text(size = 12), legend.position = "right")

b_s <- ggboxplot(simpson_div, x="Timepoint",y="Simpson", fill="Group", palette = c("#00AFBB", "gold", "#FC4E07")) +
  geom_point(aes(shape = Pollen), position = position_jitterdodge(jitter.width = 0))
alpha_plot_simp <- b_s + ggtitle("Alpha Diversity: Simpson") + ylab("Simpson Diversity Index") + theme(text = element_text(size = 12), legend.position = "right")
alpha_plot_simp


alpha_plot <- ggplot(shannon_div, mapping = aes(x = Timepoint, y = Shannon)) + 
  geom_boxplot(aes(fill = Group, shape = Pollen)) + 
  geom_point(aes(fill = Group, shape = Pollen), position = position_jitterdodge(jitter.width = 0), size = 2, color = "black") +
  scale_fill_manual(values = c("#00AFBB", "gold", "#FC4E07")) +
  ggtitle("Shannon Diversity Across Samples") +
  theme_classic()


alpha_plot_simp <- ggplot(simpson_div, mapping = aes(x = Timepoint, y = Simpson)) + 
  geom_boxplot(aes(fill = Group, shape = Pollen)) + 
  geom_point(aes(fill = Group, shape = Pollen), position = position_jitterdodge(jitter.width = 0), size = 2, color = "black") +
  scale_fill_manual(values = c("#00AFBB", "gold", "#FC4E07")) +
  ggtitle("Simpson Diversity Across Samples") +
  theme_classic()

alpha <- alpha_plot + alpha_plot_simp + plot_layout(guides = "collect", ncol = 1) + plot_annotation(tag_levels = "A", title = "Alpha Diversity") 
ggsave(file.path(fig_dir, "alpha_diversity.pdf"),
       plot = alpha,
       width = 8,
       height = 6)


#write.csv(data.alpha, file = "tables/alpha_diversity_estimates.csv")
chao1 <- data.alpha[,"Chao1"]
chao1_div <- data.frame(row.names = rownames(data.alpha), chao1, samdf$Group, samdf$Timepoint, samdf$Pollen)
colnames(chao1_div) <- c("Chao1", "Group","Timepoint", "Pollen")
#relevel the KO and WT
#chao1_div$Genotype = factor(chao1_div$Genotype, levels = c("WT", "KO"))


#alpha diveristy to make boxplots
obs <- data.alpha[,"Observed"]
obs_div <- data.frame(row.names = rownames(data.alpha), obs, samdf$Group, samdf$Timepoint, samdf$Pollen)
colnames(obs_div) <- c("Observed", "Group","Timepoint", "Pollen")

#plot boxes
b_c <- ggboxplot(chao1_div, x="Timepoint",y="Chao1", fill="Group", shape= "Pollen", add = "dotplot",palette =c("#00AFBB", "gold", "#FC4E07"))
alpha_plot_c <- b_c + ggtitle("Alpha Diversity: Chao1") + ylab("Chao1 Diversity Index") + theme(text = element_text(size = 12), legend.position = "right")

#plot boxes
b_a <- ggboxplot(obs_div, x="Timepoint",y="Observed", fill="Group", shape= "Pollen", add = "dotplot",palette =c("#00AFBB", "gold", "#FC4E07"))
alpha_plot_a <- b_a + ggtitle("Alpha Diversity: Observed") + ylab("Observed Diversity Index") + 
  theme(text = element_text(size = 12), legend.position = "right") + geom_jitter()


alpha_plot + alpha_plot_simp + alpha_plot_a + alpha_plot_c + plot_layout(guides = "collect") + plot_annotation(tag_levels = "A")


#check for normality
hist(shannon_div$Shannon)
shapiro.test(shannon_div$Shannon)

#linear regression
shanlm <- lm(Shannon ~ Group * Pollen * Timepoint, data = shannon_div)
summary(shanlm)

#check for normality
hist(simpson_div$Simpson)
shapiro.test(simpson_div$Simpson)

#linear regression
simplm <- lm(Simpson ~ Group * Pollen * Timepoint, data = simpson_div)
summary(simplm)


#run two-way anova
res.aov1 <- aov(Shannon ~ Group * Timepoint * Pollen, data = shannon_div)
s <- summary(res.aov)
s
res.aov2 <- aov(Shannon ~ Group + Timepoint + Pollen, data = shannon_div)
s2 <- summary(res.aov2)
s2


library(AICcmodavg)

model.set <- list(res.aov1, res.aov2)
model.names <- c("interaction", "factor")

AICcmodavg::aictab(model.set, modnames = model.names)

write.csv(as.data.frame(s2[[1]]),
          file = file.path(table_dir,
                           "shannon_ANOVA_manuscript.csv"),
          row.names = TRUE)

#run two-way anova
res.aov <- aov(Simpson ~ Group + Timepoint + Pollen, data = simpson_div)
s <- summary(res.aov)
s

write.csv(as.data.frame(s[[1]]),
          file = file.path(table_dir,
                           "simpson_ANOVA_manuscript.csv"),
          row.names = TRUE)


qqnorm(simpson_div$Simpson, pch = 1, frame = FALSE)
qqline(simpson_div$Simpson, col = "steelblue", lwd = 2)


# run posthoc test
thd <- TukeyHSD(res.aov)


### No significant differences in Shannon Diversity.

##PCoA
# Transform data to proportions as appropriate for Bray-Curtis distances
ps.prop <- physeqvsd
#ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))
sam_data(ps.prop)$`TP-Group` <- paste(sam_data(ps.prop)$Group, sam_data(ps.prop)$Timepoint, sep = "-") 

#ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
ord.pcoa.bray <- ordinate(ps.prop, method="PCoA", distance="bray") #for PcOA
#plot_ordination(ps.prop, ord.nmds.bray, color="Month", title="Bray NMDS", shape = "Location") + geom_point(aes(size = 1)) + scale_size_continuous(guide = "none")
beta_group = plot_ordination(ps.prop, ord.pcoa.bray, color="Group", shape = "Pollen") + 
  geom_point(size = 3) + scale_size_continuous(guide = "none") + theme(text = element_text(size = 12)) + 
  xlab("PCo1 [39.6%]")+
  ylab("PCo2 [11.2%]") + 
  stat_ellipse(aes(color = Group, linetype = Pollen)) + 
  scale_color_manual(values=c("gold", "orangered", "firebrick4")) +
  ggtitle("Beta Diversity: Group") +
  annotate("text", label = "Timepoint: p = 0.001", x = -0.04, y= 0.09, size = 3) +
  theme_classic()

beta_time = plot_ordination(ps.prop, ord.pcoa.bray, color="Timepoint", shape = "Pollen") + 
  geom_point(size = 3) + scale_size_continuous(guide = "none") + theme(text = element_text(size = 12)) + 
  xlab("PCo1 [39.6%]")+
  ylab("PCo2 [11.2%]") + 
  stat_ellipse(aes(color = Timepoint, linetype = Pollen)) + 
  ggtitle("Beta Diversity: Timepoint") +
  annotate("text", label = "Timepoint: p = 0.001", x = -0.03, y= 0.09, size = 3) +
  scale_color_manual(values=c("lightblue1", "skyblue3", "royalblue4")) +
  theme_classic()

beta_pollen = plot_ordination(ps.prop, ord.pcoa.bray, color="Pollen") + 
  geom_point(aes(size = 1)) + scale_size_continuous(guide = "none") + theme(text = element_text(size = 12)) + xlab("PCoA 1 [34.9%]")+
  ylab("PCoA 2 [15.0%]") + #stat_ellipse(aes(color = Pollen)) + 
  scale_color_manual(values=c("plum1", "plum4"))


beta_group + beta_time + beta_pollen + plot_annotation(title = "Beta Diversity (Bray PCoA)")
beta <- beta_group + beta_time + plot_annotation(title = "Beta Diversity (Bray PCoA)")
ggsave(file.path(fig_dir, "beta_diversity.pdf"),
       plot = beta,
       width = 12,
       height = 5.5)

#design
#samdf %>% group_by(Se)%>%summarise(n())
#samdf %>% group_by(Genotype)%>%summarise(n())

factors_to_test <- c("Group", "Timepoint", "Pollen") #replace with the factors in your data you want to test


#1: extract the distance
braydist.1 <- phyloseq::distance(ps.prop, "bray")
brayma <- as.matrix(braydist.1)
#2: make the data frame
sampledf.1 <- data.frame(sample_data(ps.prop))

#Check for homogeneity: BOTH WERE NOT SIGNIFICNANT
betatp <- betadisper(braydist.1, sampledf.1$Timepoint)
permutest(betatp)

betag <- betadisper(braydist.1, sampledf.1$Group)
permutest(betag)


betap <- betadisper(braydist.1, sampledf.1$Pollen)
permutest(betatp)

mil_result <- adonis2(braydist.1 ~ Group + Timepoint + Pollen, data = sampledf.1, permutations = 10000, by = "terms" )
mil_result

write.csv(as.data.frame(mil_result),
          file = file.path(table_dir,
                           "beta_div_PERMANOVA_Manuscript.csv"))

#pairwise.adonis2(braydist.1 ~ Group * Timepoint * Pollen, data = sampledf.1, by = "terms")

pairwise.perm.manova(braydist.1,c(sampledf.1$Group), p.method = "BH")
pairwise.perm.manova(braydist.1,c(sampledf.1$Timepoint), p.method = "BH")
ppm_gt <- pairwise.perm.manova(braydist.1,c(paste(sampledf.1$Group,sampledf.1$Timepoint,sep = "-")), nperm = 100000, p.method = "BH")
ppm_gp <- pairwise.perm.manova(braydist.1,c(paste(sampledf.1$Group,sampledf.1$Pollen,sep = "-")), nperm = 1000, p.method = "BH")


####### Diff abundance ANCOMBC2
library(ANCOMBC)

# out <- ancombc2(
#   data = ps,
#   tax_level = "Species",
#   fix_formula = "Group * Pollen * Timepoint",
#   p_adj_method = "BH",
#   prv_cut = 0.10,        # filter taxa present in <10% of samples
#   lib_cut = 1000,        # filter samples with <1000 reads
#   group = "Group",       # needed for the pairwise/multi-group tests below
#   struc_zero = TRUE,
#   neg_lb = TRUE,
#   alpha = 0.05,
#   global = TRUE,         # global test across all levels of Group
#   pairwise = TRUE,       # pairwise comparisons between Group levels
#   dunnet = TRUE,          # comparisons vs. reference group specifically
#   trend = FALSE
# )
# 
# res <- out$res             # main results: LFCs, SEs, p-values, q-values per taxon
# res_global <- out$res_global


# Simplified: main effects + two-way interactions only, no three-way
out_simple <- ancombc2(
  data = ps,
  tax_level = "Species",
  fix_formula = "Group + Pollen + Timepoint",
  p_adj_method = "BH",
  prv_cut = 0.10,
  lib_cut = 1000,
  group = "Group",
  struc_zero = TRUE,
  neg_lb = TRUE,
  global = TRUE,
  pairwise = TRUE
)

res_simple <- out_simple$res             # main results: LFCs, SEs, p-values, q-values per taxon
res_global_simple <- out_simple$res_global


ps_rl <- ps
sample_data(ps_rl)$Group <- factor(sample_data(ps_rl)$Group, levels = c("Heat Stress", "Control", "Heat Shock")) 

# Simplified: main effects + two-way interactions only, no three-way
out_simple_rl <- ancombc2(
  data = ps_rl,
  tax_level = "Species",
  fix_formula = "Group + Pollen + Timepoint",
  p_adj_method = "BH",
  prv_cut = 0.10,
  lib_cut = 1000,
  group = "Group",
  struc_zero = TRUE,
  neg_lb = TRUE,
  global = TRUE,
  pairwise = TRUE
)

res_simple_rl <- out_simple_rl$res             # main results: LFCs, SEs, p-values, q-values per taxon
res_global_simple_rl <- out_simple_rl$res_global


####### Rel abundance #########

#this combines genus and species columns to make plots better when looking at species
no.na = !is.na(tax_table(ps.prop)[,"Genus"]) & !is.na(tax_table(ps.prop)[,"Species"])
tax_table(ps.prop)[no.na][,"Species"] = paste(tax_table(ps.prop)[no.na][,"Genus"], tax_table(ps.prop)[no.na][,"Species"])
#ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))


### aggolomerate_taxa
ps.prop_spp <- tax_glom(ps.prop, taxrank = "Species")
ps.prop_gen <- tax_glom(ps.prop, taxrank = "Genus")
ps.prop_fam <- tax_glom(ps.prop, taxrank = "Family")

ldf <- psmelt(ps.prop_spp)
write.csv(ldf,
          file = file.path(table_dir,
                           "species_abundance_values_bee.csv"),
          row.names = FALSE)

gdf <- psmelt(ps.prop_gen)
fdf <- psmelt(ps.prop_fam)

#species
gtone <- ldf %>% 
  group_by(Species) %>% 
  summarize(Mean = mean(Abundance)) %>%
  arrange(-Mean) 
#genus
fgtone <- gdf %>% 
  group_by(Genus) %>% 
  summarize(Mean = mean(Abundance *100)) %>%
  arrange(-Mean) 
#family
cgtone <- fdf %>% 
  group_by(Family) %>% 
  summarize(Mean = mean(Abundance *100)) %>%
  arrange(-Mean) 


lgt_sub <- subset(gtone, Mean > 1.3)
fgt_sub <- subset(fgtone, Mean >= 1)
cgt_sub <- subset(cgtone, Mean >= 1)


#color pallette

c25 <- c(
  "dodgerblue2", "#E31A1C", # red
  "green4",
  "#6A3D9A", # purple
  "#FF7F00", # orange
  "black", "gold1",
  "skyblue2", "#FB9A99", # lt pink
  "palegreen2",
  "#CAB2D6", # lt purple
  "#FDBF6F", # lt orange
  "gray70", "khaki2",
  "maroon", "orchid1", "deeppink1", "blue1", "steelblue4",
  "darkturquoise", "green1", "yellow4", "yellow3",
  "darkorange4", "brown"
)

c16 <-  c("dodgerblue2", "#E31A1C", "green4", "#6A3D9A", "#FF7F00", "black",
          "gold1", "skyblue2", "palegreen2", "#FDBF6F", "gray70", 
          "maroon", "orchid1", "darkturquoise", "darkorange4", "brown") 

#barplot
top20 <- names(sort(taxa_sums(ps), decreasing=TRUE))[1:100]
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU/sum(OTU))
#ps.top20 <- prune_taxa(top20, ps.top20)
# b = plot_bar(ps.top20, x="Genotype", fill="Genus") + facet_wrap(~Se, scales="free_x")
# taxa_bar_genus <- b+geom_bar(aes(fill=Genus), stat="identity", position = "stack") +
#   scale_fill_brewer(palette = "Set1")

for_gg <- ldf
for_gg$Species[which(!for_gg$Species %in% lgt_sub$Species)] <- "Other (<1%)"

for_gg$Species <- factor(for_gg$Species, levels = c(unique(for_gg$Species[which(for_gg$Species != "Other (<1%)")]),"Other (<1%)"))
for_gg$Timepoint <- factor(for_gg$Timepoint, levels = c("D0", "D7","D14"))

#this makes it a stacked barplot based off percent in the sample
pct <- ggplot(data = subset(for_gg, !is.na(Species) & Species != "Other (<1%)"), 
              mapping = aes_string(x = "Timepoint",y = "Abundance"))  +
  geom_bar(aes(color=Species, fill=Species), stat="identity", position="fill") +
  facet_grid(Pollen~Group, scales="free_x", switch = "y")  +  theme_bw() +
  theme(legend.text = element_text(face = "italic"))

# pct <- ggplot(data = subset(for_gg, !is.na(Species)), 
#               mapping = aes_string(x = "Timepoint",y = "Abundance"))  +
#   geom_bar(aes(color=Species, fill=Species), stat="identity", position="stack") +
#   facet_grid(Pollen~Group, scales="free_x", switch = "y")  +  theme_bw() +
#   theme(legend.text = element_text(face = "italic"))

#plot species
#spp <- pct + scale_colour_manual(values = c25) + scale_fill_manual(values = c25)
spp <- pct + scale_colour_brewer(palette = "Paired") + scale_fill_brewer(palette = "Paired")
spp_l <- spp + ggtitle("Relative Abundance of Bacterial Species") 
spp_l
ggsave(file.path(fig_dir, "relative_abundance.pdf"),
       plot = spp_l,
       width = 7,
       height = 4)



########## Differential abundance ###########
# Extract counts for just this taxon, at species level
ps_sp <- tax_glom(ps, taxrank = "Species")

# get the Bias-adjusted estimates from ANCBOMBC2 
samp_frac <- out_simple$samp_frac 
samp_frac[is.na(samp_frac)] <- 0 # Handle missing values

# Extract and log-transform your count table
log_obs_abn <- log(microbiome::abundances(ps_sp) + 1)

# Apply the bias adjustment
bias_adj_abn <- t(t(log_obs_abn) - samp_frac)

otu_table(ps_sp) <- otu_table(bias_adj_abn, taxa_are_rows = T)

#only pull bombella intestini
taxon_ps <- prune_taxa(taxa_names(ps_sp)[
  tax_table(ps_sp)[, "Species"] == "intestini"
], ps_sp)

# Get relative abundance (or CLR, if that's what you used in the model)
#ps_rel <- transform_sample_counts(taxon_ps, function(x) x / sum(sample_sums(ps_sp)))

df <- data.frame(
  abundance = as.vector(otu_table(taxon_ps)),
  sample_data(ps_rel)
)

bi_plot <- ggplot(df, aes(x = Group, y = abundance, fill = Group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
  #scale_y_continuous(trans = "log10") +   # relative abundance is often skewed
  labs(
    y = "ANCOM-BC2 Bias-adjusted abundance",
    x = NULL,
    title = "*Bombella intestini* abundance<br>by treatment group"
  ) +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        plot.title = element_markdown()) +
  geom_signif(
    comparisons = list(c("Control", "Heat Stress"), c("Heat Shock", "Heat Stress")),
    annotations = c("***", "***"),
    y_position = c(8.25, 8.75),
    tip_length = 0,
    textsize = 5
  ) +
  scale_fill_manual(values = c("#00AFBB", "gold", "#FC4E07"))

desi <- 
"
AAD
BCD
"

hb_microplot <- alpha_plot + beta_group + beta_time + bi_plot + plot_layout(design = desi) + plot_annotation(tag_levels = "a")
 
ggsave(plot = hb_microplot,
       filename = file.path(fig_dir, "bee_microbiome_manuscript.pdf"),
       width = 14,
       height = 5.75)

ggsave(plot = hb_microplot,
       filename = file.path(fig_dir, "bee_microbiome_manuscript.png"),
       width = 14.5,
       height = 5.75,
       dpi = 300)

ggsave(plot = hb_microplot,
       filename = file.path(fig_dir, "bee_microbiome_manuscript.tiff"),
       width = 14.5,
       height = 6,
       dpi = 300)

write.csv(res_simple_rl,
          file = file.path(table_dir,
                           "Differential_Abundance_Results_table.csv"),
          row.names = FALSE)

# #Deseq doesnt like the parentheses in the factors
# ps@sam_data$Se <- gsub("Se\\(-\\)","Se-",  ps@sam_data$Se)
# ps@sam_data$Se <- gsub("Se\\(\\+\\)","Se+",  ps@sam_data$Se)
# 
# ps@sam_data$Se <- gsub("Se-","Se_neg",  ps@sam_data$Se)
# ps@sam_data$Se <- gsub("Se\\+","Se_pos",  ps@sam_data$Se)
# #pseudocount had to be added to abundance table
# ps@otu_table <- ps@otu_table + 1

ps_spp <- tax_glom(ps, taxrank = "Species")
### with help from https://oxfordcms.github.io/OCMS-blog/bioinformatics/Example-16S-rRNA-Analysis
hbdds <- phyloseq_to_deseq2(ps_spp, ~Group + Timepoint + Pollen + 
                              Group:Timepoint + Group:Pollen + Timepoint:Pollen +
                              Group:Timepoint:Pollen)

#hbdds <- estimateSizeFactors(hbdds, type = "iterate")
hbdds <- DESeq(hbdds, test = "LRT", reduced = ~1)

#keep <- rowSums(counts(hbdds) >= 10) >= 24
#hbdds <- hbdds[keep,]
res <- results(hbdds)

#transform counts
nt <- normTransform(hbdds)
ntdf <- data.frame(assay(nt))


res2 <- data.frame(res@listData)
rownames(res2) <- rownames(res)

#get diferentially abundant taxa
res.diff <- res2[res2$padj < 0.05 & !(is.na(res2$padj)),]

# Get number different
ndiff <- nrow(res.diff)
df <- data.frame("Number DE" = ndiff)
knitr::kable(df, caption="number of genes differentially expressed at p < 0.05")

# Get matrix with diff ASV's
ntdf.diff <- ntdf[rownames(res.diff),]
ntdf.diff <- ntdf.diff[order(rownames(ntdf.diff)),]

#get max annotation for taxa
sig_dif_taxa <- data.frame(tax_table(ps)[which(rownames(tax_table(ps)) %in% rownames(ntdf.diff)),] )
sig_dif_taxa <- sig_dif_taxa[order(rownames(sig_dif_taxa)),]
sig_dif_taxa$max_annotation <- sig_dif_taxa[cbind(1:nrow(sig_dif_taxa), max.col(!is.na(sig_dif_taxa), ties.method = 'last'))]


#ntdf.diff$tax <- sig_dif_taxa$Phylum

df <- as.data.frame(colData(hbdds)[,c("Group", "Timepoint", "Pollen")])
colnames(ntdf.diff) <- rownames(df)

#svg("figures/fungal_heatmap_diff_abundant.svg", height = 7.5, width = 9)
hm <- pheatmap(as.matrix(ntdf.diff), cluster_rows=T, show_rownames=T, show_colnames = F,
         cluster_cols=T, annotation_col=df, labels_row = sig_dif_taxa$max_annotation)
#dev.off()

pdf(file.path(fig_dir, "heatmap_DA.pdf"),
    width = 8,
    height = 6)
pheatmap(as.matrix(ntdf.diff),
         cluster_rows = TRUE,
         show_rownames = TRUE,
         show_colnames = FALSE,
         cluster_cols = TRUE,
         annotation_col = df,
         labels_row = sig_dif_taxa$max_annotation)
dev.off()


####### Relative abundance of specific taxa ##########

ldf
ldf$Species[which(!ldf$Species %in% lgt_sub$Species)] <- "Other (<1%)"
ldfh <- subset(ldf, Species != "Other (<1%)")

stat.test <- subset(ldfh) %>%
  group_by(Species) %>%
  anova_test(Abundance ~ Group * Timepoint * Pollen) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance()

write.csv(stat.test,
          file = file.path(table_dir,
                           "original_analysis",
                           "diff_abun_ANOVA_p.adj.csv"))


#only test the ones that were significant after p-adjustment from anova. also, only pay attention to the factors that were significant.
tow <- subset(ldfh, Species == "Bifidobacterium asteroides") %>% tukey_hsd(Abundance ~ Timepoint)
tow2 <- subset(ldfh, Species == "Bombella intestini") %>% tukey_hsd(Abundance ~ Group)

write.csv(tow,
          file = file.path(table_dir,
                           "original_analysis",
                           "diff_abun_BIF_ASTEROIDES_TUKEY.csv"))

write.csv(tow2,
          file = file.path(table_dir,
                           "original_analysis",
                           "diff_abun_BOM_INTESTINI_TUKEY.csv"))


rel_abun_plot <- ggplot(ldfh, mapping = aes(x = Timepoint, y = Abundance, fill = Group, shape = Pollen)) + 
  geom_bar(position = "dodge", stat = "identity") + ylab("Normalized Abundance") + 
  geom_point(aes(fill = Group, shape = Pollen), position = position_jitterdodge(jitter.width = 0.0001, dodge.width = 1), size = 1.25, color = "black") +
  scale_fill_manual(values = c("#00AFBB", "gold", "#FC4E07")) + facet_wrap(~Species, scales = "fixed") + ggtitle("Normalized Abundance of Top Taxa") +
  theme_classic() + theme(strip.text.x = element_text(face = "italic", size = 11))
   #+ stat_compare_means()
rel_abun_plot

ggsave(plot = rel_abun_plot,
       filename = file.path(fig_dir, "rel_abun_top_tax_updated.pdf"),
       width = 11,
       height = 6)


# #make plot
# ldfh |> tidyplot(x = Timepoint, y=Abundance, color = Group, shape = Pollen) |> 
#   #dplyr::filter(Gene %in% c("Fer2LCH", "Fer3HCH", "Fer1HCH", "Elp1")) |> 
#   #add_mean_dash() |> 
#   #add_sem_errorbar() |> 
#   add_boxplot() |> 
#   add_data_points_jitter() |>
#   #add_test_asterisks(hide_info = T) |>
#   remove_x_axis_title() |> 
#   #adjust_y_axis(title = "Normalized Read Counts") |>
#   adjust_size(width = 150, height = 40) |> 
#   adjust_x_axis(rotate_labels = TRUE) |>
#   split_plot(by = Species)  |>
#   #add(patchwork::plot_annotation(title = "Day 7: Expression of Ferritin Domain-Containing Genes",
#   #                               theme = theme(plot.title = element_text(size = 9)))) |>
#   save_plot(file.path(fig_dir, "abundant_taxa_Lauren.pdf"))


