library(vegan)
library(ggplot2)
library(dplyr)
library(multcomp)
library(lmerTest)
library(ggpubr) 
library(pairwiseAdonis)
library(car)

rm(list = ls())

taxonomy <- read.csv("16S-OTU.csv")
sample <- grep("AU|BR|NZ|SA", names(taxonomy), value = TRUE)
tax2 <- taxonomy[,sample]
tax2$species <- taxonomy$RDP.species
tax2$species <- paste(seq_len(nrow(tax2)), sep = ".", tax2$species)
rownames(tax2) <- tax2$species
pc <- as.data.frame(t(tax2))
pc <- pc[-1,]
pc <- tibble::rownames_to_column(pc, var = "Sample_ID")

pc_levels <- read.csv("metadata.csv")

pc <- left_join(pc_levels, pc, by = join_by(Sample_ID))

pc[is.na(pc)] <- 0
pc[,12:ncol(pc)] <- apply(pc[,12:ncol(pc)], 2, as.numeric)

com <- pc[,12:ncol(pc)]


#creating column with species richness 
sp_richess <- specnumber(com)
pc$Sp_Richness <- sp_richess
pc <- pc %>% dplyr::select(Sp_Richness, everything())

# creating column with species diversity
sp_diversity <- fisher.alpha(com)
pc$Sp_Diversity <- sp_diversity
pc <- pc %>% dplyr::select(Sp_Diversity, everything())


### Richness

leveneTest(Sp_Richness ~ Species, data = pc)
oneway.test(Sp_Richness ~ Species, var.equal = F, data = pc)

lmer_rich <- lmer(Sp_Richness ~ Migratory_status + (1|Site) + (1|Sample_name), data = pc)
anova(lmer_rich)

richness_summary <- pc %>%
  group_by(Species) %>%
  summarise(
    Mean_Richness = mean(Sp_Richness, na.rm = TRUE),
    SE_Richness = sd(Sp_Richness, na.rm = TRUE) / sqrt(sum(!is.na(Sp_Richness)))
  )

richness_summary

#checking normality of residuals
plot(lmer_rich)
qqnorm(residuals(lmer_rich))

pal<- c("#3CB44B", "#E6194B", "blue")
ggboxplot(pc, x = "Species", y = "Sp_Richness", color = "Migratory_status") + theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 9)) +scale_color_manual(values = pal) +xlab("Whale Species") + ylab("Bacterial Species Richness")


###  Fisher's alpha diversity
leveneTest(Sp_Diversity ~ Species, data = pc)
oneway.test(Sp_Diversity ~ Species, var.equal = F, data = pc)

lmer_div <- lmer(Sp_Diversity ~ Migratory_status +  (1|Site) + (1|Sample_name), data = pc)
anova(lmer_div)

plot(lmer_div)
qqnorm(residuals(lmer_div))

div_summary <- pc %>%
  group_by(Species) %>%
  summarise(
    Mean_Div = mean(Sp_Diversity, na.rm = TRUE),
    SE_Div = sd(Sp_Diversity, na.rm = TRUE) / sqrt(sum(!is.na(Sp_Diversity)))
  )
div_summary

ggboxplot(pc, x = "Species", y = "Sp_Diversity", color = "Migratory_status") + theme(axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 9))+scale_color_manual(values = pal) +xlab("Whale Species") + ylab("Bacterial Diversity (Fisher's Alpha)")


### Taxonomic composition / beta diversity

#Hellinger transformation
hel_com <- decostand(com, method = "hellinger")

perm <- adonis2(hel_com ~ Species + Site, data = pc, permutations = 999, by = "terms")
perm

hel_dist <- vegdist(hel_com, method = "bray")
pairwise.adonis2(hel_dist ~ Migratory_status, data = pc, perm = 999)

#UniFrac distances
library(phyloseq)
library(ape)
treeNJ <- read.tree("16S-tree-NJ.newick")

otu_tab <- taxonomy[,13:ncol(taxonomy)]
rownames(otu_tab) <- taxonomy$OTU
otu <- otu_table(otu_tab, taxa_are_rows = TRUE)

samp <- sample_data(pc_levels)
rownames(samp) <- pc_levels$Sample_ID

physeq <- phyloseq(otu, samp, treeNJ)

unifrac_dist <- phyloseq::UniFrac(physeq, weighted = T, normalized = TRUE)

perm2 <- adonis2(unifrac_dist ~ Species + Site, data = pc_levels, permutations = 999, by = "terms")
perm2
pairwise.adonis2(unifrac_dist ~ Migratory_status, data = pc_levels, perm = 999)


# Perform PCA on the community matrix

pca_result <- prcomp(hel_com, scale. = TRUE)
summary(pca_result)
#lmer(PC1 ~ Species + (1|Sample_name), data = pca_scores) #justifies not using strata as within replicates as variation is not much

pca_scores <- as.data.frame(pca_result$x)
pca_scores$Species <- pc$Species
pca_scores$Migratory_status <- pc$Migratory_status

var_explained <- summary(pca_result)$importance[2, 1:2] * 100  # PC1 and PC2
xlab_text <- paste0("PC1 (", round(var_explained[1], 1), "%)")
ylab_text <- paste0("PC2 (", round(var_explained[2], 1), "%)")

#PCA plot

pal<- c("#E6BEFF","#911EB4","#4363D8")

ggplot(pca_scores, aes(x = PC1, y = PC2, color = Migratory_status, shape = Species)) +
  geom_point(size = 3) + 
  theme_minimal() +scale_color_manual(values = pal) +labs(x = xlab_text, y = ylab_text) 


########### ALDEx2 differentiation analysis

library(ALDEx2)
library(tidyverse)

# Sum counts per genus
genus_mat <- taxonomy %>%
  dplyr::select(-OTU) %>%
  group_by(genus) %>%
  summarise(across(where(is.numeric), sum)) %>%
  ungroup()

# Convert back to matrix
genus_mat <- genus_mat %>%
  column_to_rownames("genus") %>%
  as.matrix()

group <- as.character(pc2$Species)

# CLR transformation with Monte Carlo sampling
ald <- aldex.clr(
  reads = genus_mat,
  conds = group,
  mc.samples = 128,
  denom = "all"
)

#statistical tests
ald_ttest  <- aldex.ttest(ald)
ald_effect <- aldex.effect(ald)

#combining results
ald_res <- data.frame(
  ald_ttest,
  ald_effect,
  taxon = rownames(ald_ttest)
)

head(ald_res)

#significant taxa
sig_taxa <- ald_res %>%
  filter(we.eBH < 0.05)

nrow(sig_taxa)

sig_taxa <- sig_taxa %>%
  left_join(taxonomy, by = c("taxon" = "OTU"))

sig_taxa$enriched <- ifelse(sig_taxa$diff.btw > 0, "Bryde's", "SRW")
table(sig_taxa$enriched)

#plots

ald_res$enriched <- ifelse(ald_res$diff.btw > 0, "Bryde's", "SRW")

ggplot(ald_res, aes(x = effect, y = -log10(we.eBH), color = enriched)) +
  geom_point(alpha = 0.6) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  theme_classic() +
  scale_color_manual(values = c("Bryde's" = "#1f77b4", "SRW" = "#ff7f0e")) +
  labs(
    x = "ALDEx2 effect size",
    y = "-log10 adjusted P-value",
    color = "Enriched in"
  )

top_taxa <- sig_taxa %>%
  arrange(desc(abs(effect))) %>%
  slice(1:20)
top_taxa$enriched <- ifelse(top_taxa$diff.btw > 0, "Bryde's", "SRW")

ggplot(top_taxa, aes(x = reorder(taxon, effect),
                     y = effect,
                     fill = enriched)) +
  geom_col() +
  coord_flip() +
  theme_classic() +
  labs(
    x = "Taxon",
    y = "ALDEx2 effect size",
    fill = "Enriched in"
  ) +
  scale_fill_manual(values = c("Bryde's" = "#1f77b4", "SRW" = "#ff7f0e"))



####### Summarizing richness and composition in microeco
library(microeco)
library(magrittr)

pc1 <- read.csv("16S-OTU.csv")
sample <- grep("AU|BR|NZ|SA", names(pc1), value = TRUE)
pc <- pc1[, c(1:12, which(names(pc1) %in% sample))]
pc[is.na(pc)] <- 0
taxonomy <- pc[,1:12]
rownames(taxonomy) <- pc$OTU
taxonomy %<>% tidy_taxonomy
otu_table1 <- pc[,13:ncol(pc)]
rownames(otu_table1) <- pc$OTU
otu_table1[,1:ncol(otu_table1)] <- apply(otu_table1[,1:ncol(otu_table1)], 2, as.numeric)

levels <- read.csv("metadata.csv")
rownames(levels) <-levels$Sample_ID

mt <- microtable$new(otu_table = otu_table1, sample_table = levels, tax_table = taxonomy) 

dataset1$tidy_dataset()

dataset1$sample_sums() %>% range

mt <- clone(dataset1)

#Calculate the taxa abundance at each taxonomic rank using cal_abund(). This function generate a list called taxa_abund stored in the microtable object. This list contains several data frame of the abundance information at each taxonomic rank.
mt$cal_abund()

#alpha diversity
mt$cal_alphadiv(PD = FALSE)

#beta diversity 
mt$cal_betadiv(unifrac = F)

#Below step repeated with taxarank = "family" and "genus"
t1 <- trans_abund$new(dataset = mt, taxrank = "phylum", groupmean = "Species")
classabundance <- t1$data_abund
write.csv(classabundance, "phylum-abundance.csv")

pal <- c("darkseagreen2", "seagreen4", "lightyellow3", "lightyellow2", "lightgoldenrod", "khaki4","cadetblue1", "deepskyblue", "deepskyblue4", "darkorchid4", "maroon3", "lightcoral", "orange", "yellow",  "olivedrab2")
t1 <- trans_abund$new(dataset = mt, taxrank = "phylum", ntaxa = 10)
t1$plot_bar(others_color = "grey70", facet = "Migratory_status", xtext_keep = FALSE, legend_text_italic = FALSE, color_values = pal) +labs(x = "Samples") 

#Venn diagram
# merge samples as one community for each group
mt$sample_table$Migratory_status <- factor(mt$sample_table$Migratory_status)
tmp <- mt$merge_samples("Migratory_status")
t1 <- trans_venn$new(tmp)
t1$plot_venn()


####### Core microbiome analysis
library(tidyverse)

otu_df <- read.csv("16S-OTU-noreps.csv")
levels <- read.csv("metadata-noreps.csv")

 a# Sum counts per genus
 genus_mat <- otu_df %>%
   dplyr::select(-OTU) %>%
   group_by(genus) %>%
   summarise(across(where(is.numeric), sum)) %>%
   ungroup()
 
 # Convert back to matrix
 genus_mat <- genus_mat %>%
   column_to_rownames("genus") %>%
   as.matrix()
 
 genus_mat <- as.data.frame(genus_mat)
 srw_genus <- grep("AU|NZ|SA", names(genus_mat), value = TRUE)
 br_genus <- grep("BR", names(genus_mat), value = TRUE)
 srw_mat <- genus_mat[, srw_genus, drop = FALSE]
 br_mat  <- genus_mat[, br_genus,  drop = FALSE]
 
 #1. Filtering out genera with <0.001 relative abundance across all samples
 
 otu_total_abundance <- rowSums(srw_mat)  
 otu_rel_abundance <- otu_total_abundance / sum(otu_total_abundance)  
 keep_otus <- otu_rel_abundance >= 0.001  
 tax_filtered <- srw_mat[keep_otus, ]  
 
 #2. Filtering genera present in 100%, 95% and 90% of the samples
 
 core <- tax_filtered %>% filter(if_all(everything(), ~ . > 0))
 core95 <- tax_filtered %>% filter(rowMeans(. > 0) >= 0.95)
 core90 <- tax_filtered %>% filter(rowMeans(. > 0) >= 0.90)
 
 core_rel <- core95 / colSums(core95)  
 core_rel <- as.data.frame(core_rel)  
 core_long <- core_rel %>%
   rownames_to_column(var = "Genus") %>%
   pivot_longer(-Genus, names_to = "Sample", values_to = "RelativeAbundance")
 
core_long <- core_long %>% left_join(levels, by = c("Sample" = "Sample_ID"))

pal <-  c( "#E6194B",  "#911EB4", "#4363D8", "#E6BEFF","#F58231","yellow", "#3CB44B", "#46F0F0", "#F032E6", "#BCF60C", "#FABEBE","#008080",  "#9A6324", "#FFFAC8", "#800000", "#AAFFC3", "#808000", "#FFD8B1", "#000075", "#808080", "#FFFFFF", "#000000", "#A9A9A9", "#87CEEB", "#7B68EE","#FFE119")

ggplot(core_long, aes(x=Migratory_status, weight=RelativeAbundance, fill=factor(Genus))) + geom_bar(position="fill") + ylab("Relative abundance of reads") + labs(fill = "Core taxa (95%)") + theme_minimal() + theme(axis.ticks.x = element_blank())+xlab("") + scale_fill_manual(values = pal)


######### Functional analysis

library(ALDEx2)
library(tidyverse)
library(dplyr)
library(ggplot2)

rm(list = ls())

top_ec_cat
# Load metadata
metadata <- read.csv("metadata.csv")

# Read the EC or KO predicted metagenome file
ec_abund <- read_tsv("EC.tsv")

ec_abund2 <- ec_abund %>% dplyr::select("function", any_of(metadata$Sample_ID))

ec_mat <- ec_abund2 %>%
  column_to_rownames("function") %>%
  as.matrix()

ec_mat_int <- round(ec_mat)

group <- metadata$Species
stopifnot(length(group) == ncol(ec_mat_int))

ald_ec <- aldex.clr(
  reads = ec_mat_int,
  conds = group,
  mc.samples = 128,
  denom = "all"
)

ec_ttest  <- aldex.ttest(ald_ec)
ec_effect <- aldex.effect(ald_ec)

ec_res <- data.frame(
  ec_ttest,
  ec_effect,
  EC = rownames(ec_ttest)
)

sig_ec <- ec_res %>%
  filter(we.eBH < 0.05) %>%
  mutate(enriched = ifelse(diff.btw > 0, "Bryde's", "SRW"))


# Reorder ECs by effect size
sig_ec <- sig_ec %>%
  arrange(diff.btw) %>%
  mutate(EC = factor(EC, levels = EC))


##### reading in EC names and mapping to numbers
ec_table <-read.csv("ec_table.csv")
sig_ec_names <- sig_ec %>%
  left_join(ec_table, by = "EC")

top_ec <- sig_ec_names %>% slice_max(abs(diff.btw), n = 20)

ggplot(top_ec, aes(x = reorder(enzyme_name, diff.btw), y = diff.btw, fill = enriched)) +
  geom_col() +
  coord_flip() +
  labs(
    x = "Enzyme function",
    y = "ALDEx2 effect size", fill = "Enriched in"
  ) +
  theme_classic() +
  scale_fill_manual(values = c("Bryde's" = "#1f77b4", "SRW" = "#ff7f0e"))


### Collapsing ECs into metabolic categories based on leading nymbers
ec_class_map <- tibble(
  ec_class = as.character(1:6),
  category = c(
    "Oxidoreductase",
    "Transferase",
    "Hydrolase",
    "Lyase",
    "Isomerase",
    "Ligase"
  )
)

sig_ec_cat <- sig_ec_named %>%
  mutate(
    ec_class = sub("\\..*", "", EC)
  ) %>%
  left_join(ec_class_map, by = "ec_class")

cat_summary <- sig_ec_cat %>%
  group_by(enriched, category) %>%
  summarise(
    n_ec = n(),
    mean_effect = mean(diff.btw),
    .groups = "drop"
  )

#functional classes enriched in the two whale gut microbiomes
ggplot(cat_summary, aes( x = category, y = n_ec,
                         fill = enriched)) + geom_col(position = "dodge") + coord_flip() +
  labs(x = "EC category", y = "Number of ECs",fill = NULL) +
  theme_classic() +
  theme(panel.grid.major.y = element_blank()) +scale_fill_manual(values = c("Bryde's" = "#1f77b4", "SRW" = "#ff7f0e"))




top_ec_cat <- top_ec %>%
  mutate(
    ec_class = sub("\\..*", "", EC)
  ) %>%
  left_join(ec_class_map, by = "ec_class")


ggplot(top_ec_cat,
       aes(x = reorder(enzyme_name, diff.btw),
           y = diff.btw,
           fill = enriched)) +
  geom_col() +
  coord_flip() +
  geom_text(
    aes(
      y = diff.btw / 2,
      label = category
    ),
    color = "white",
    size = 3
  ) +
  scale_fill_manual(values = c("Bryde's" = "#1f77b4", "SRW" = "#ff7f0e")) +
  theme_classic() +
  labs(
    x = "Enzyme function",
    y = "ALDEx2 effect size",
    fill = "Enriched in"
  )



