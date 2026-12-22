# Script to generate the stacked bar plot fo the singleM results
library(ggplot2)
library(tidyverse)
library(scales)
library(RColorBrewer)

# Read the data table
setwd("~/GGenomics/results/singleM/")
phylum <- read.table("all.merged.profile.out.tsv", header = TRUE, sep = "\t")

# Format columns name
colnames(phylum) <- gsub("DKF_client20261022_rd2_CH_","",colnames(phylum))

# Transform the DF in long format
long_phylum <- phylum %>%
  pivot_longer(cols = starts_with("MG0"),
               names_to = "sample",
               values_to = "Relative Abundance")

# Label taxa < 1 % as other - This means that e.g. Bacillota can be <0.02% in sample 1 and is labeled as other but in sample 2 is higher than 0.02% and has its own color distinct from "Other" color. 
long_clean <- long_phylum %>%
  mutate(taxa = if_else(`Relative Abundance` < 1, "Other", taxonomy))%>%
  filter(taxa != "unassigned") %>%
  group_by(sample, taxa) %>%
  summarise(`Relative Abundance` = sum(`Relative Abundance`), .groups = "drop")

# Edit legend text and colors for plot
long_clean$taxa <- gsub("Root; d__","", long_clean$taxa)
long_clean$taxa <- gsub(";.*;",";",long_clean$taxa)
pal <- colorRampPalette(brewer.pal(12, "Paired"))(15)


# Generate the stacked bar plot
a <- ggplot(data = long_clean, aes(fill = taxa, x = sample, y = `Relative Abundance`)) +
  geom_bar(position="fill", stat="identity", width = 0.5) + theme_bw() + scale_y_continuous(labels = percent) + theme(axis.title.x = element_blank(),axis.text.x = element_text(angle = 45, hjust = 1)) + scale_fill_manual(values = pal) + labs(fill = "Phylum")

## Alpha diversity of each sample ###
otus <- read.table("all.merged.otu_table.tsv", sep = "\t", header = TRUE)

# Each marker gene should be treated separately and should target both Bacteria and Archaea https://github.com/wwood/singlem/issues/296 (e.g. S3.2.ribosomal_protein_L3_rplC). This means that the marker gene contains different OTUs and alpha diversity should be calculated on each marker gene.

# To check the list of marker genes: apptainer run singleM.sif metapackage --describe
library(vegan)

# Alpha diversity for gene S3.1.ribosomal_protein_L2_rplB
# Create the wide table of each of the Bacteria + Archaea marker gene
### rplB -> 50S ribosomal protein L2
rplb <- otus %>%
  filter(gene == "S3.1.ribosomal_protein_L2_rplB") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rplb) <- rplb$sample
rplb <- rplb[,-1]
rplb <- as.matrix(rplb)

### rplC -> 50S ribosomal protein L3
rplC <- otus %>%
  filter(gene == "S3.2.ribosomal_protein_L3_rplC") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rplC) <- rplC$sample
rplC <- rplC[,-1]
rplC <- as.matrix(rplC)

### rplN -> 50S ribosomal protein L14
rplN <- otus %>%
  filter(gene == "S3.3.ribosomal_protein_L14b_L23e_rplN") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rplN) <- rplN$sample
rplN <- rplN[,-1]
rplN <- as.matrix(rplN)

### rplP ->  50S ribosomal protein L16
rplP <- otus %>%
  filter(gene == "S3.4.ribosomal_protein_L16_L10E_rplP") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rplP) <- rplP$sample
rplP <- rplP[,-1]
rplP <- as.matrix(rplP)

### rpsB  -> 30S ribosomal protein L2
rpsB <- otus %>%
  filter(gene == "S3.5.ribosomal_protein_S2_rpsB") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rpsB) <- rpsB$sample
rpsB <- rpsB[,-1]
rpsB <- as.matrix(rpsB)

### s5 ->  30S ribosomal protein S5
s5 <- otus %>%
  filter(gene == "S3.6.ribosomal_protein_S5") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(s5) <- s5$sample
s5 <- s5[,-1]
s5 <- as.matrix(s5)

### s7 -> 60S ribosomal protein L7
s7 <- otus %>%
  filter(gene == "S3.7.ribosomal_protein_S7") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(s7) <- s7$sample
s7 <- s7[,-1]
s7 <- as.matrix(s7)

### S23 -> Ribosomal protein S12/S23 
s23 <- otus %>%
  filter(gene == "S3.8.ribosomal_protein_S12_S23") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(s23) <- s23$sample
s23 <- s23[,-1]
s23 <- as.matrix(s23)

### S13e -> SSU ribosomal protein S15p (S13e) 
s13e <- otus %>%
  filter(gene == "S3.9.ribosomal_protein_S15P_S13e") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(s13e) <- s13e$sample
s13e <- s13e[,-1]
s13e <- as.matrix(s13e)

### rpsS -> 30S ribosomal protein S19 
rpsS <- otus %>%
  filter(gene == "S3.10.ribosomal_protein_S19_rpsS") %>%
  select(sample, sequence, num_hits) %>%
  pivot_wider(names_from = sequence, values_from = num_hits, values_fill = 0) %>%
  as.data.frame()

rownames(rpsS) <- rpsS$sample
rpsS <- rpsS[,-1]
rpsS <- as.matrix(rpsS)

# Alpha diversity
shannon_rplb <- diversity(rplb, index = "shannon")
shannon_rplC <- diversity(rplC, index = "shannon")
shannon_rplN <- diversity(rplN, index = "shannon")
shannon_rplP <- diversity(rplP, index = "shannon")
shannon_rpsB <- diversity(rpsB, index = "shannon")
shannon_s5 <- diversity(s5, index = "shannon")
shannon_s7 <- diversity(s7, index = "shannon")
shannon_s23 <- diversity(s23, index = "shannon")
shannon_s13e <- diversity(s13e, index = "shannon")
shannon_rpsS <- diversity(rpsS, index = "shannon")

# Make shannon a df and arrange for plotting
shannon_rplb <- shannon_rplb %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rplB", Sample = row.names(.))
shannon_rplC <- shannon_rplC %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rplC", Sample = row.names(.))
shannon_rplN <- shannon_rplN %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rplN", Sample = row.names(.))
shannon_rplP <- shannon_rplP %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rplP", Sample = row.names(.))
shannon_rpsB <- shannon_rpsB %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rpsB", Sample = row.names(.))
shannon_s5 <- shannon_s5 %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "s5", Sample = row.names(.))
shannon_s7 <- shannon_s7 %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "s7", Sample = row.names(.))
shannon_s23 <- shannon_s23 %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "s23", Sample = row.names(.))
shannon_s13e <- shannon_s13e %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "s13e", Sample = row.names(.))
shannon_rpsS <- shannon_rpsS %>%
  as.data.frame() %>%
  set_names("Shannon Index") %>%
  mutate(marker = "rpsS", Sample = row.names(.))

b <- rbind(shannon_rplC, shannon_rplN, shannon_rplb, shannon_rplP, shannon_rpsB, shannon_s5,shannon_s7, shannon_s23, shannon_s13e, shannon_rpsS )%>%
  remove_rownames() %>%
  mutate(Sample = str_remove_all(Sample,"DKF_client20261022_rd2_CH_")) %>%
  ggplot(aes(x = Sample, y = `Shannon Index`))+
  geom_boxplot(outliers = FALSE, width = 0.5) + geom_jitter(width = 0.2) +
  theme_bw() +
  theme(axis.title.x = element_blank(),axis.text.x = element_text(angle = 45, hjust = 1))

library(ggpubr)
ggarrange(
  a, b,
  labels = c("A", "B"),
  ncol = 1, nrow = 2,
  common.legend = FALSE,
  legend = "bottom"
)







