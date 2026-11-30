# ---- Load packages ----
library(ggplot2)
library(tidyverse)
library(vegan)
library(ape)
library(phyloseq)
library(GUniFrac)
library(emmeans)
library(patchwork)
library(cowplot)
# (optional) set working directory to directory of this R script:
# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# R script to perform diversity analyses comparing different microbiome environments to hospital sink drains

# USER INPUTS - load EITHER rarefied or non-rarefied data:
# FOR ANALYSIS OF RAREFIED DATA:
bracken_sepcies_file <- "all_samples_rarefied_bracken_species_merged-t10.tsv"
gracken_tree <- "gracken_species_ncbi_tree-rarefied-t10.tree"
gracken_otu <- "gracken_species_ncbi_tree-rarefied-t10.otu.csv"
bracken_genus_file <- "all_samples_rarefied_bracken_genus_merged-t10-mpa.tsv"
ARG_files_directory <- "ARGs/rarefied-rgi_gene_mapping_data/"
metadata_file <- "all_samples-rarefied.csv"

# FOR ANALYSIS OF NON-RAREFIED DATA:
bracken_sepcies_file <- "all_samples_bracken_species_merged_nonrarefied-thresh10.tsv"
gracken_tree <- "gracken_species_ncbi_tree-nonrarefied-thresh10.tree"
gracken_otu <- "gracken_species_ncbi_tree-nonrarefied-thresh10.otu.csv"
bracken_genus_file <- "all_samples_bracken_genus_merged_nonrarefied-thresh10-mpa.tsv"
ARG_files_directory <- "ARGs/nonrarefied-rgi_gene_mapping_data/"
metadata_file <- "all_samples-nonrarefied.csv"


# ---- Load data ----
bracken <- read.delim(bracken_species_file, check.names = FALSE)
meta <- read.csv(metadata_file)

# ---- Create short names for x-axis ----
meta$Sample <- as.character(meta$Sample)

meta$Env_short <- sub("-.*", "", meta$Sample)

# define order for x-axis
meta$Env_short <- factor(
  meta$Env_short,
  levels = c("S", 
             "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW")
)

# ---- subdivide sink studies ----
meta$SinkStudy <- NA

meta$SinkStudy[meta$Env == "HOSPITAL-SINK"] <-
  sub("^S-([A-Z]+)[0-9]+$", "\\1",
      meta$Sample[meta$Env == "HOSPITAL-SINK"])

meta$SinkStudy[meta$Env != "HOSPITAL-SINK"] <- "Other"

# add sink study abbreviation to Env
meta$Env_plot <- ifelse(
  meta$SinkStudy != "Other",
  paste0(meta$Env, "_", meta$SinkStudy),
  meta$Env
)

#also do for Env_short
meta$Env_plot_short <- ifelse(
  meta$SinkStudy != "Other",
  paste0(meta$SinkStudy),
  as.character(meta$Env_short)
)

#redefine order for x-axis
meta$Env_plot_short <- factor(
  meta$Env_plot_short,
  levels = c("S", "CH", "CO", "KO", 
             "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW")
)



# ---- define custom colours for each environment ----
env_cols <- c(
  "BUILT-ENVIRONMENT" = "#55F1D2",
  "FRESHWATER" = "#FFD65C",
  "HUMAN-GUT" = "#7AAB5F",
  "HUMAN-SKIN" = "#ED4551",
  "MARINE" = "#A8A49F",
  "PEAT" = "#F3689B",
  "RHIZOSPHERE" = "#72C0A9",
  "SOIL" = "#FF7E33",
  "THERMAL-SPRING" = "#947BD3",
  "WWTP" = "#E1A3C9"
)

sink_cols <- c(
  "HOSPITAL-SINK" = "#4A77BF",
  "HOSPITAL-SINK_S"  = "#253F6A",
  "HOSPITAL-SINK_CH" = "#3A62A6",
  "HOSPITAL-SINK_CO" = "#688ECA",
  "HOSPITAL-SINK_KO" = "#A4BBDF"
)


# and add different shape to highlight own study samples
meta$ShapeGroup <- "Other"
meta$ShapeGroup[meta$SinkStudy == "S"] <- "MyStudy"



# ---------------------------------
# Build abundance table (counts)
# ---------------------------------
rownames(bracken) <- bracken$name

bracken_num <- bracken %>%
  select(ends_with("_num"))

colnames(bracken_num) <- gsub("_num$", "", colnames(bracken_num))

# transpose → samples x taxa
bracken_t <- t(bracken_num) %>% as.data.frame()
bracken_t[] <- lapply(bracken_t, as.numeric)

# match metadata order
bracken_t <- bracken_t[meta$Sample, ]

# Convert counts to relative abundances for bray-curtis
bracken_rel <- decostand(bracken_t, method = "total")

# ---------------------------------------------
# Build phylogeny for phylogeny-based analyses
# ---------------------------------------------

#run gracken to generate tree from bracken files
#in bash:
#gracken --input_dir bracken_output_thresh1/reports/ --out_prefix bracken_output_thresh1/gracken_species_ncbi_tree --mode bracken

# read the otu table and convert it to matrix, using the species column as row names
otu_tbl <- read.csv(
  gracken_otu,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
otu_mat <- as.matrix(otu_tbl[, (which(names(otu_tbl) == "species") + 1):ncol(otu_tbl)])
rownames(otu_mat) <- otu_tbl$species
otu_mat[is.na(otu_mat)] <- 0
otu_table_ps <- otu_table(otu_mat, taxa_are_rows = TRUE)


# load the tree
tree_ps <- phy_tree(read.tree(gracken_tree))

# create the phyloseq object
ps <- phyloseq(otu_table_ps, tree_ps)

# clean phyloseq sample names
colnames(otu_table(ps)) <- colnames(otu_table(ps)) %>%
  gsub("\\-rarefied.bracken-t10$", "", .) %>%
  gsub("\\.bracken$", "", .)




#   ▄▄▄▄   ▄▄▄      ▄▄▄▄▄▄▄   ▄▄▄   ▄▄▄   ▄▄▄▄                                    
# ▄██▀▀██▄ ███      ███▀▀███▄ ███   ███ ▄██▀▀██▄                                  
# ███  ███ ███      ███▄▄███▀ █████████ ███  ███                                  
# ███▀▀███ ███      ███▀▀▀▀   ███▀▀▀███ ███▀▀███                                  
# ███  ███ ████████ ███       ███   ███ ███  ███         
#
# ▄▄▄▄▄▄   ▄▄▄▄▄ ▄▄▄▄  ▄▄▄▄  ▄▄▄▄▄▄▄ ▄▄▄▄▄▄▄    ▄▄▄▄▄▄▄ ▄▄▄▄▄ ▄▄▄▄▄▄▄▄▄ ▄▄▄   ▄▄▄ 
# ███▀▀██▄  ███  ▀███  ███▀ ███▀▀▀▀▀ ███▀▀███▄ █████▀▀▀  ███  ▀▀▀███▀▀▀ ███   ███ 
# ███  ███  ███   ███  ███  ███▄▄    ███▄▄███▀  ▀████▄   ███     ███    ▀███▄███▀ 
# ███  ███  ███   ███▄▄███  ███      ███▀▀██▄     ▀████  ███     ███      ▀███▀   
# ██████▀  ▄███▄   ▀████▀   ▀███████ ███  ▀███ ███████▀ ▄███▄    ███       ███    



# -----------------------------
# FUNCTION: ALPHA DIVERSITY
# -----------------------------
calc_alpha <- function(community, meta) {
  
  calc_richness <- rowSums(community > 0)
  calc_shannon  <- diversity(community, index = "shannon")
  calc_simpson  <- diversity(community, index = "simpson")
  
  # Pielou's evenness
  calc_pielou <- calc_shannon / log(calc_richness)
  
  df <- data.frame(
    Sample = rownames(community),
    richness = calc_richness,
    shannon = calc_shannon,
    simpson = calc_simpson,
    pielou = calc_pielou
  )
  
  merge(df, meta, by = "Sample")
}

alpha_diversity <- calc_alpha(bracken_t, meta)


# -----------------------------
# FUNCTION: ALPHA PLOTS
# -----------------------------
plot_alpha <- function(df, metric, title, ytitle) {
  
  ggplot(df, aes_string(
    x = "Env_plot_short",
    y = metric,
    colour = "Env_plot",
    fill = "Env_plot"
  )) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(aes(shape = ShapeGroup,
                    colour = Env_plot),
                width = 0.2, 
                size = 3, 
                alpha = 0.8) +
    geom_vline(
      xintercept = 5,
      linetype = "dotted",
      linewidth = 0.8,
      alpha = 0.3
    ) +
    labs(
      title = title,
      x = "Environment",
      y = ytitle,
      colour = "Microbiome",
      fill = "Microbiome"
    ) +
    scale_x_discrete(
      drop = FALSE,
      limits = c(
        "S", "CH", "CO", "KO",
        "",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      ),
      breaks = c(
        "S", "CH", "CO", "KO",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      )
    ) +
    # scale_y_continuous(
    #   breaks = scales::breaks_width(2000)
    # ) +
    scale_colour_manual(values = c(env_cols, sink_cols)) +
    scale_fill_manual(values = c(env_cols, sink_cols)) +
    scale_shape_manual(
      values = c(
        "Other" = 16,
        "MyStudy" = 17
      )
    ) +
    theme_minimal(base_size = 18) +
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      panel.grid.major = element_blank(),  # remove major grid lines
      panel.grid.minor = element_blank(),  # remove minor grid lines
      # panel.background = element_blank(),  # remove panel background
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12),
      axis.ticks.x.bottom = element_line(linewidth = 0.6),
      plot.title = element_text(face = "bold", size = 14)
    )
}


# ---- Plot alpha ----


(richness_plot <- plot_alpha(alpha_diversity, "richness", "Species richness", "Observed richness"))
(shannon_plot <- plot_alpha(alpha_diversity, "shannon", "Shannon diversity", "Shannon diversity index"))
(simpson_plot <- plot_alpha(alpha_diversity, "simpson", "Simpson", "Simpson index"))


plot_alpha(alpha_diversity,"pielou","Pielou's evenness","Pielou's evenness (J)")

# ---------------------------------
# ALPHA DIVERSITY STATISTICS
# ---------------------------------

# Make sure Env_plot is a factor
alpha_diversity$Env_plot <- factor(alpha_diversity$Env_plot)

# Check group sizes
table(alpha_diversity$Env_plot)


# -----------------------------
# SPECIES RICHNESS
# -----------------------------

richness_model <- lm(richness ~ Env_plot, data = alpha_diversity)

# Overall test for effect of microbiome environment
anova(richness_model)

# Estimated marginal means
richness_emmeans <- emmeans(
  richness_model,
  ~ Env_plot
)

# All pairwise comparisons, Tukey-adjusted
richness_pairs <- pairs(
  richness_emmeans,
  adjust = "tukey"
)

# View results
richness_pairs


# -----------------------------
# SHANNON DIVERSITY
# -----------------------------

shannon_model <- lm(shannon ~ Env_plot, data = alpha_diversity)

# Overall test for effect of microbiome environment
anova(shannon_model)

# Estimated marginal means
shannon_emmeans <- emmeans(
  shannon_model,
  ~ Env_plot
)

# All pairwise comparisons, Tukey-adjusted
shannon_pairs <- pairs(
  shannon_emmeans,
  adjust = "tukey"
)

# View results
shannon_pairs


#------
#save results as table

# Convert to data frames
richness_pairs_df <- as.data.frame(richness_pairs)
shannon_pairs_df  <- as.data.frame(shannon_pairs)

richness_emmeans_df <- as.data.frame(richness_emmeans)
shannon_emmeans_df  <- as.data.frame(shannon_emmeans)


##########################
#repeat with sinks grouped as one 

# Make sure Env is a factor
alpha_diversity$Env <- factor(alpha_diversity$Env)

# Check group sizes
table(alpha_diversity$Env)


# -----------------------------
# SPECIES RICHNESS
# -----------------------------

richness_model_groupedsinks <- lm(richness ~ Env, data = alpha_diversity)

# Overall test for effect of microbiome environment
anova(richness_model_groupedsinks)

# Estimated marginal means
richness_emmeans_groupedsinks <- emmeans(
  richness_model_groupedsinks,
  ~ Env
)

# All pairwise comparisons, Tukey-adjusted
richness_pairs_groupedsinks <- pairs(
  richness_emmeans_groupedsinks,
  adjust = "tukey"
)

# View results
richness_pairs_groupedsinks


# -----------------------------
# SHANNON DIVERSITY
# -----------------------------

shannon_model_groupedsinks <- lm(shannon ~ Env, data = alpha_diversity)

# Overall test for effect of microbiome environment
anova(shannon_model_groupedsinks)

# Estimated marginal means
shannon_emmeans_groupedsinks <- emmeans(
  shannon_model_groupedsinks,
  ~ Env
)

# All pairwise comparisons, Tukey-adjusted
shannon_pairs_groupedsinks <- pairs(
  shannon_emmeans_groupedsinks,
  adjust = "tukey"
)

# View results
shannon_pairs_groupedsinks


#------
#save results as table

# Convert to data frames
richness_pairs_groupedsinks_df <- as.data.frame(richness_pairs_groupedsinks)
shannon_pairs_groupedsinks_df  <- as.data.frame(shannon_pairs_groupedsinks)

richness_emmeans_groupedsinks_df <- as.data.frame(richness_emmeans_groupedsinks)
shannon_emmeans_groupedsinks_df  <- as.data.frame(shannon_emmeans_groupedsinks)




# ▄▄▄▄▄▄▄    ▄▄▄▄▄▄▄ ▄▄▄▄▄▄▄▄▄   ▄▄▄▄                                             
# ███▀▀███▄ ███▀▀▀▀▀ ▀▀▀███▀▀▀ ▄██▀▀██▄                                           
# ███▄▄███▀ ███▄▄       ███    ███  ███                                           
# ███  ███▄ ███         ███    ███▀▀███                                           
# ████████▀ ▀███████    ███    ███  ███                                           
# 
# ▄▄▄▄▄▄   ▄▄▄▄▄ ▄▄▄▄  ▄▄▄▄  ▄▄▄▄▄▄▄ ▄▄▄▄▄▄▄    ▄▄▄▄▄▄▄ ▄▄▄▄▄ ▄▄▄▄▄▄▄▄▄ ▄▄▄   ▄▄▄ 
# ███▀▀██▄  ███  ▀███  ███▀ ███▀▀▀▀▀ ███▀▀███▄ █████▀▀▀  ███  ▀▀▀███▀▀▀ ███   ███ 
# ███  ███  ███   ███  ███  ███▄▄    ███▄▄███▀  ▀████▄   ███     ███    ▀███▄███▀ 
# ███  ███  ███   ███▄▄███  ███      ███▀▀██▄     ▀████  ███     ███      ▀███▀   
# ██████▀  ▄███▄   ▀████▀   ▀███████ ███  ▀███ ███████▀ ▄███▄    ███       ███    




# -----------------------------
# CALCULATE UNIFRAC
# -----------------------------

# extract OTU matrix
otu_unifrac <- as(otu_table(ps), "matrix")

# samples x taxa
if(taxa_are_rows(ps)) {
  otu_unifrac <- t(otu_unifrac)
}

storage.mode(otu_unifrac) <- "numeric"

# Resolve the multifurcating NCBI root
# while retaining the original taxonomy structure
tree_unifrac <- ape::multi2di(
  phy_tree(ps),
  random = FALSE
)

# check tree
is.rooted(tree_unifrac)
is.binary(tree_unifrac)

# keep only taxa present in both the OTU table and tree
common_taxa <- intersect(
  colnames(otu_unifrac),
  tree_unifrac$tip.label
)

otu_unifrac <- otu_unifrac[, common_taxa, drop = FALSE]
tree_unifrac <- ape::keep.tip(
  tree_unifrac,
  common_taxa
)

# check OTU/tree matching
identical(
  colnames(otu_unifrac),
  tree_unifrac$tip.label
)

# compute UniFrac
unifrac_res <- GUniFrac(
  otu_unifrac,
  tree_unifrac,
  alpha = c(0, 1)
)$unifracs

# distances
uunifrac <- unifrac_res[, , "d_UW"]   # unweighted UniFrac
wunifrac <- unifrac_res[, , "d_1"]    # weighted UniFrac


# -----------------------------
# FUNCTION: BETA DIVERSITY + PLOT
# -----------------------------
run_beta <- function(dist_mat, meta, method_name) {
  
  pcoa_res <- cmdscale(dist_mat, k = 2, eig = TRUE)
  
  pcoa_df <- as.data.frame(pcoa_res$points)
  colnames(pcoa_df) <- c("PCo1", "PCo2")
  pcoa_df$Sample <- rownames(pcoa_df)
  
  pcoa_df <- left_join(pcoa_df, meta, by = "Sample")
  
  
  # variance explained
  eig_vals <- pcoa_res$eig
  var_exp <- eig_vals / sum(eig_vals[eig_vals > 0])
  
  var1 <- round(var_exp[1] * 100, 1)
  var2 <- round(var_exp[2] * 100, 1)
  
  # convex hulls
  hulls <- pcoa_df %>%
    group_by(Env) %>%
    dplyr::slice(chull(PCo1, PCo2)) %>%
    ungroup()
  
  # plot
  p <- ggplot(pcoa_df, aes(PCo1, PCo2, colour = Env_plot)) +
    geom_polygon(data = hulls,
                 aes(fill = Env),
                 alpha = 0.2,
                 colour = NA) +
    geom_point(
      aes(shape = ShapeGroup,
          colour = Env_plot),
      size = 3,
      alpha = 0.8
    ) +
    # geom_point(size = 4, alpha = 0.8) +
    stat_ellipse(aes(group = Env, colour = Env),
                 linewidth = 1.2, alpha = 0.5) +
    scale_colour_manual(values = c(env_cols, sink_cols)) +
    scale_fill_manual(values = c(env_cols, sink_cols)) +
    scale_shape_manual(
      values = c(
        "Other" = 16,
        "MyStudy" = 17
      )
    ) +
    labs(
      title = paste(method_name, "PCoA"),
      x = paste0("PCoA1 (", var1, "%)"),
      y = paste0("PCoA2 (", var2, "%)"),
      colour = "Microbiome",
      fill = "Microbiome"
    ) +
    theme_minimal(base_size = 18) +
    theme_minimal(base_size = 18) +
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      panel.grid.major = element_blank(),  # remove major grid lines
      panel.grid.minor = element_blank(),  # remove minor grid lines
      panel.background = element_blank(),  # remove panel background
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12),
      axis.ticks.x.bottom = element_line(linewidth = 0.6),
      plot.title = element_text(face = "bold", size = 14)
    )
  
  print(p)
  
  # PERMANOVA
  adonis <- adonis2(dist_mat ~ Env, data = meta, permutations = 999)
  
  # dispersion
  bd <- betadisper(dist_mat, meta$Env)
  bd_test <- permutest(bd, permutations = 999)
  
  cat("\n")
  cat("====================================\n")
  cat("PERMANOVA:", method_name, "\n")
  cat("====================================\n")
  print(adonis)
  
  cat("\n")
  cat("====================================\n")
  cat("BETADISPER:", method_name, "\n")
  cat("====================================\n")
  print(bd_test)
  
  list(beta = dist_mat, plot = p, adonis = adonis, dispersion = bd_test)
}


# ---- Run beta ----

bray_curtis <- run_beta(
  vegdist(bracken_rel, method = "bray"), 
  meta, 
  "Bray-Curtis"
)

bray_curtis_plot <- bray_curtis$plot

jaccard <- run_beta(
  vegdist(bracken_t, method = "jaccard", binary = TRUE), 
  meta, 
  "Jaccard"
)

jaccard_plot <- jaccard$plot

unifrac_unweighted <- run_beta(
  as.dist(uunifrac),
  meta,
  "Unweighted UniFrac"
)

uunifrac_plot <- unifrac_unweighted$plot

unifrac_weighted <- run_beta(
  as.dist(wunifrac),
  meta,
  "Weighted UniFrac"
)

wunifrac_plot <- unifrac_weighted$plot



######m
#more beta stats 


run_pairwise_adonis <- function(dist_mat, meta, method_name) {
  
  groups <- unique(meta$Env)
  comparisons <- combn(groups, 2, simplify = FALSE)
  
  results <- lapply(comparisons, function(x) {
    
    keep <- meta$Env %in% x
    
    d <- as.dist(as.matrix(dist_mat)[keep, keep])
    m <- droplevels(meta[keep, ])
    
    test <- adonis2(
      d ~ Env,
      data = m,
      permutations = 999
    )
    
    data.frame(
      group1 = x[1],
      group2 = x[2],
      F = test$F[1],
      R2 = test$R2[1],
      p = test$`Pr(>F)`[1]
    )
  })
  
  results <- bind_rows(results)
  
  # Correct for multiple pairwise comparisons
  results$p_adjusted <- p.adjust(results$p, method = "BH")
  
  cat("\n")
  cat("====================================\n")
  cat("PAIRWISE PERMANOVA:", method_name, "\n")
  cat("====================================\n")
  print(results)
  
  return(results)
}

bray_pairwise <- run_pairwise_adonis(
  bray_curtis$beta,
  meta,
  "Bray-Curtis"
)

uunifrac_pairwise <- run_pairwise_adonis(
  unifrac_unweighted$beta,
  meta,
  "Unweighted UniFrac"
)



#      ██ ██    ██ ███████ ████████    
#      ██ ██    ██ ██         ██       
#      ██ ██    ██ ███████    ██       
# ██   ██ ██    ██      ██    ██       
#  █████   ██████  ███████    ██       
# 
# 
# ███████ ██ ███    ██ ██   ██ ███████ 
# ██      ██ ████   ██ ██  ██  ██      
# ███████ ██ ██ ██  ██ █████   ███████ 
#      ██ ██ ██  ██ ██ ██  ██       ██ 
# ███████ ██ ██   ████ ██   ██ ███████ 



bracken_sinks <- bracken_num[, grepl("^S-", colnames(bracken_num))]
meta_sinks <- meta %>%
  filter(grepl("^S-", Sample))

#add metadata column for study
meta_sinks <- meta_sinks %>%
  mutate(
    Study = sub("^S-([A-Z]+).*", "\\1", Sample)
  )

# transpose → samples x taxa
bracken_sinks_t <- t(bracken_sinks) %>% as.data.frame()
bracken_sinks_t[] <- lapply(bracken_sinks_t, as.numeric)

# match metadata order
bracken_sinks_t <- bracken_sinks_t[meta_sinks$Sample, ]

bracken_sinks_rel <- decostand(bracken_sinks_t, method = "total")

# -----------------------------
# FUNCTION: BETA DIVERSITY + PLOT
# -----------------------------
run_beta_sinks <- function(community, meta, method_name) {
  
  # Bray-Curtis
  bray <- vegdist(community, method = "bray")
  
  pcoa_res <- cmdscale(bray, k = 2, eig = TRUE)
  
  pcoa_df <- as.data.frame(pcoa_res$points)
  colnames(pcoa_df) <- c("PCo1", "PCo2")
  pcoa_df$Sample <- rownames(pcoa_df)
  
  pcoa_df <- left_join(pcoa_df, meta, by = "Sample")
  
  # variance explained
  eig_vals <- pcoa_res$eig
  var_exp <- eig_vals / sum(eig_vals[eig_vals > 0])
  
  var1 <- round(var_exp[1] * 100, 1)
  var2 <- round(var_exp[2] * 100, 1)
  
  # convex hulls
  hulls <- pcoa_df %>%
    group_by(Env_plot) %>%
    dplyr::slice(chull(PCo1, PCo2)) %>%
    ungroup()
  
  # plot
  p <- ggplot(pcoa_df, aes(PCo1, PCo2, colour = Env_plot)) +
    geom_polygon(data = hulls,
                 aes(fill = Env_plot),
                 alpha = 0.2,
                 colour = NA) +
    geom_point(
      aes(shape = ShapeGroup,
          colour = Env_plot),
      size = 3,
      alpha = 0.8
    ) +
    # geom_point(size = 4, alpha = 0.8) +
    stat_ellipse(aes(group = Env_plot, colour = Env_plot),
                 linewidth = 1.2, alpha = 0.5) +
    scale_colour_manual(values = c(env_cols, sink_cols)) +
    scale_fill_manual(values = c(env_cols, sink_cols)) +
    scale_shape_manual(
      values = c(
        "Other" = 16,
        "MyStudy" = 17
      )
    ) +
    labs(
      title = paste("Bray-Curtis PCoA", method_name),
      x = paste0("PCoA1 (", var1, "%)"),
      y = paste0("PCoA2 (", var2, "%)"),
      colour = "Microbiome",
      fill = "Microbiome"
    ) +
    theme_minimal(base_size = 18) +
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      panel.grid.major = element_blank(),  # remove major grid lines
      panel.grid.minor = element_blank(),  # remove minor grid lines
      panel.background = element_blank(),  # remove panel background
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12),
      axis.ticks.x.bottom = element_line(),
      plot.title = element_text(face = "bold", size = 14)
    )
      
  
  print(p)
  
  # PERMANOVA
  adonis <- adonis2(bray ~ Study, data = meta, permutations = 999)
  
  # dispersion
  bd <- betadisper(bray, meta$Study)
  bd_test <- anova(bd)
  
  cat("\n")
  cat("====================================\n")
  cat("PERMANOVA:", method_name, "\n")
  cat("====================================\n")
  print(adonis)
  
  cat("\n")
  cat("====================================\n")
  cat("BETADISPER:", method_name, "\n")
  cat("====================================\n")
  print(bd_test)
  
  list(bray = bray, plot = p, adonis = adonis, dispersion = bd_test)
}

# ---- Run beta ----

(bray_sinks <- run_beta_sinks(bracken_sinks_rel, meta_sinks, "- sinks"))

run_pairwise_adonis_sinks <- function(dist_mat, meta, method_name) {
  
  groups <- unique(meta$Study)
  comparisons <- combn(groups, 2, simplify = FALSE)
  
  results <- lapply(comparisons, function(x) {
    
    keep <- meta$Study %in% x
    
    d <- as.dist(as.matrix(dist_mat)[keep, keep])
    m <- droplevels(meta[keep, ])
    
    test <- adonis2(
      d ~ Study,
      data = m,
      permutations = 999
    )
    
    data.frame(
      group1 = x[1],
      group2 = x[2],
      F = test$F[1],
      R2 = test$R2[1],
      p = test$`Pr(>F)`[1]
    )
  })
  
  results <- bind_rows(results)
  results$p_adjusted <- p.adjust(results$p, method = "BH")
  
  print(results)
  
  return(results)
}

bray_pairwise_sinks <- run_pairwise_adonis_sinks(
  bray_sinks$bray,
  meta_sinks,
  "Bray-Curtis"
)




#  ██████ ██       █████  ███████ ███████ ██ ███████ ██  ██████  █████  ████████ ██  ██████  ███    ██ 
# ██      ██      ██   ██ ██      ██      ██ ██      ██ ██      ██   ██    ██    ██ ██    ██ ████   ██ 
# ██      ██      ███████ ███████ ███████ ██ █████   ██ ██      ███████    ██    ██ ██    ██ ██ ██  ██ 
# ██      ██      ██   ██      ██      ██ ██ ██      ██ ██      ██   ██    ██    ██ ██    ██ ██  ██ ██ 
#  ██████ ███████ ██   ██ ███████ ███████ ██ ██      ██  ██████ ██   ██    ██    ██  ██████  ██   ████ 
# 
# 
# ███████ ██████   █████   ██████ ████████ ██  ██████  ███    ██ ███████                               
# ██      ██   ██ ██   ██ ██         ██    ██ ██    ██ ████   ██ ██                                    
# █████   ██████  ███████ ██         ██    ██ ██    ██ ██ ██  ██ ███████                               
# ██      ██   ██ ██   ██ ██         ██    ██ ██    ██ ██  ██ ██      ██                               
# ██      ██   ██ ██   ██  ██████    ██    ██  ██████  ██   ████ ███████                               



meta <- meta %>%
  mutate(classified_percent = classified_frac * 100) 

(classification_plot <- ggplot(meta, aes(x = Env_plot_short,
                                         y = classified_percent,
                                         fill = Env_plot,
                                         colour = Env_plot)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(aes(shape = ShapeGroup,
                    colour = Env_plot),
                width = 0.2, 
                size = 3, 
                alpha = 0.8) +
    geom_vline(
      xintercept = 5,
      linetype = "dotted",
      linewidth = 0.8,
      alpha = 0.3
    ) +
    labs(
      title = "Kraken2 classification rate",
      x = "Environment",
      y = "Classified reads (%)",
      colour = "Microbiome",
      fill = "Microbiome"
    ) +
    scale_x_discrete(
      drop = FALSE,
      limits = c(
        "S", "CH", "CO", "KO",
        "",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      ),
      breaks = c(
        "S", "CH", "CO", "KO",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      )
    ) +
    scale_y_continuous(
      breaks = seq(20, 100, by = 20),
      limits = c(0, 100)
    ) +
    scale_colour_manual(values = c(env_cols, sink_cols)) +
    scale_fill_manual(values = c(env_cols, sink_cols)) +
    scale_shape_manual(
      values = c(
        "Other" = 16,
        "MyStudy" = 17
      )
    ) +
    theme_minimal(base_size = 18) +
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      panel.grid.major = element_blank(),  # remove major grid lines
      panel.grid.minor = element_blank(),  # remove minor grid lines
      panel.background = element_blank(),  # remove panel background
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12),
      axis.ticks.x.bottom = element_line(),
      plot.title = element_text(face = "bold", size = 14)
    )
)





# ████████  █████  ██   ██  ██████  ███    ██  ██████  ███    ███ ██  ██████ 
#    ██    ██   ██  ██ ██  ██    ██ ████   ██ ██    ██ ████  ████ ██ ██      
#    ██    ███████   ███   ██    ██ ██ ██  ██ ██    ██ ██ ████ ██ ██ ██      
#    ██    ██   ██  ██ ██  ██    ██ ██  ██ ██ ██    ██ ██  ██  ██ ██ ██      
#    ██    ██   ██ ██   ██  ██████  ██   ████  ██████  ██      ██ ██  ██████ 
# 
# 
# ██████  ██████   ██████  ███████ ██ ██      ███████ ███████                
# ██   ██ ██   ██ ██    ██ ██      ██ ██      ██      ██                     
# ██████  ██████  ██    ██ █████   ██ ██      █████   ███████                
# ██      ██   ██ ██    ██ ██      ██ ██      ██           ██                
# ██      ██   ██  ██████  ██      ██ ███████ ███████ ███████                


#########################################################
#######################  KRAKEN  ########################
#########################################################
## grouping by phylum:
####################################################

process_bracken_phylum <- function(
    bracken_file,
    threshold = 5,
    max_genera_for_other = 2,
    include_unclassified = TRUE
) {
  
  # =========================================================
  # LOAD
  # =========================================================
  
  bracken <- read.csv(
    bracken_file,
    sep = "\t",
    header = TRUE,
    check.names = FALSE
  )
  
  required_meta <- c(
    "Sample",
    "total",
    "unclassified_frac"
  )
  
  if (!all(required_meta %in% colnames(meta))) {
    stop(
      "meta must contain: ",
      paste(required_meta, collapse = ", ")
    )
  }
  
  
  # =========================================================
  # EXTRACT PHYLUM AND GENUS FROM MPA NAME
  # =========================================================
  
  bracken$phylum <- sub(
    ".*\\|p__([^|]+).*",
    "\\1",
    bracken$name
  )
  
  bracken$genus <- sub(
    ".*\\|g__([^|]+)$",
    "\\1",
    bracken$name
  )
  
  cat("\n")
  cat("=========================================================\n")
  cat("CHECK TAXONOMY EXTRACTION\n")
  cat("=========================================================\n")
  
  print(
    head(
      bracken[, c("name", "phylum", "genus")],
      20
    )
  )
  
  
  # =========================================================
  # LONG FORMAT
  # =========================================================
  
  num_cols <- grep(
    "_num$",
    colnames(bracken),
    value = TRUE
  )
  
  long_list <- lapply(num_cols, function(col) {
    
    sample <- sub("_num$", "", col)
    
    data.frame(
      name_mpa = bracken$name,
      phylum = bracken$phylum,
      genus = bracken$genus,
      sample = sample,
      num = bracken[[col]],
      stringsAsFactors = FALSE
    )
  })
  
  long <- do.call(rbind, long_list)
  
  
  # =========================================================
  # ADD TOTAL READS
  # =========================================================
  
  long$total <- meta$total[
    match(long$sample, meta$Sample)
  ]
  
  # =========================================================
  # CALCULATE TRUE BRACKEN FRACTION
  # =========================================================
  
  long$frac <- long$num / long$total
  
  
  # =========================================================
  # DETERMINE WHICH GENERA MEET THE THRESHOLD
  #
  # A genus qualifies if it reaches the threshold in at least
  # one sample.
  # =========================================================
  
  genus_max <- aggregate(
    frac ~ phylum + genus,
    data = long,
    FUN = max
  )
  
  genus_max$qualifies <- (
    genus_max$frac >= threshold / 100
  )
  
  
  # =========================================================
  # COUNT QUALIFYING GENERA WITHIN EACH PHYLUM
  # =========================================================
  
  qualifying <- genus_max[
    genus_max$qualifies,
    c("phylum", "genus")
  ]
  
  phylum_counts <- aggregate(
    genus ~ phylum,
    data = qualifying,
    FUN = length
  )
  
  colnames(phylum_counts)[2] <- "n_qualifying"
  
  
  # Include phyla with zero qualifying genera
  all_phyla <- unique(long$phylum)
  
  phylum_counts <- merge(
    data.frame(phylum = all_phyla),
    phylum_counts,
    by = "phylum",
    all.x = TRUE
  )
  
  phylum_counts$n_qualifying[
    is.na(phylum_counts$n_qualifying)
  ] <- 0
  
  
  # =========================================================
  # DETERMINE WHICH PHYLA ARE COLLAPSED TO "Other"
  #
  # <=2 qualifying genera:
  #     phylum becomes "Other"
  #
  # >2 qualifying genera:
  #     original phylum retained
  # =========================================================
  
  phylum_counts$collapse_phylum <- (
    phylum_counts$n_qualifying <= max_genera_for_other
  )
  
  
  # Lookup for phylum status
  phylum_lookup <- setNames(
    phylum_counts$collapse_phylum,
    phylum_counts$phylum
  )
  
  
  # =========================================================
  # DETERMINE WHETHER EACH ORIGINAL GENUS QUALIFIES
  # =========================================================
  
  genus_key <- paste(
    long$phylum,
    long$genus,
    sep = "|||"
  )
  
  qualifying_key <- paste(
    qualifying$phylum,
    qualifying$genus,
    sep = "|||"
  )
  
  long$qualifies <- genus_key %in% qualifying_key
  
  
  # =========================================================
  # ASSIGN OUTPUT PHYLUM
  # =========================================================
  
  long$output_phylum <- ifelse(
    phylum_lookup[long$phylum],
    "Other",
    long$phylum
  )
  
  
  # =========================================================
  # ASSIGN OUTPUT GENUS
  #
  # IMPORTANT:
  #
  # Qualifying genera retain their names even when their
  # phylum has been moved into "Other".
  #
  # Non-qualifying genera become "Other".
  # =========================================================
  
  long$output_genus <- ifelse(
    long$qualifies,
    long$genus,
    "Other"
  )
  
  
  # =========================================================
  # ASSIGN OUTPUT MPA NAME
  #
  # Qualifying genera retain their original MPA name.
  #
  # All collapsed genera are simply called "Other".
  # =========================================================
  
  long$output_name_mpa <- ifelse(
    long$qualifies,
    long$name_mpa,
    "Other"
  )
  
  
  # =========================================================
  # COLLAPSE ABUNDANCES
  # =========================================================
  
  grouped <- aggregate(
    frac ~ output_name_mpa +
      output_phylum +
      output_genus +
      sample,
    data = long,
    FUN = sum
  )
  
  
  # Rename columns
  colnames(grouped)[1:3] <- c(
    "name_mpa",
    "phylum",
    "genus"
  )
  
  
  # =========================================================
  # WIDE FORMAT
  # =========================================================
  
  wide <- reshape(
    grouped,
    timevar = "sample",
    idvar = c(
      "name_mpa",
      "phylum",
      "genus"
    ),
    direction = "wide"
  )
  
  colnames(wide) <- sub(
    "^frac\\.",
    "",
    colnames(wide)
  )
  
  wide[is.na(wide)] <- 0
  
  
  # =========================================================
  # ADD UNCLASSIFIED
  #
  # IMPORTANT:
  # Use unclassified_frac directly from the stats table.
  # Do NOT recalculate it and do NOT renormalise afterwards.
  # =========================================================
  
  if (include_unclassified) {
    
    unclassified <- data.frame(
      name_mpa = "Unclassified",
      phylum = "Unclassified",
      genus = "Unclassified",
      stringsAsFactors = FALSE
    )
    
    for (sample in meta$Sample) {
      
      unclassified[[sample]] <- meta$unclassified_frac[
        meta$Sample == sample
      ]
    }
    
    wide <- rbind(
      wide,
      unclassified
    )
  }
  
  
  # =========================================================
  # NORMALISE TO TOTAL = 1
  #
  # If include_unclassified = TRUE:
  #   classified + unclassified = 1
  #
  # If include_unclassified = FALSE:
  #   classified taxa are rescaled to sum to 1
  # =========================================================
  
  sample_cols <- setdiff(
    colnames(wide),
    c(
      "name_mpa",
      "phylum",
      "genus"
    )
  )
  
  wide[, sample_cols] <- sweep(
    wide[, sample_cols],
    2,
    colSums(wide[, sample_cols]),
    "/"
  )
  
  
  # =========================================================
  # ORDERING
  # =========================================================
  
  wide$mean_abundance <- rowMeans(
    wide[, sample_cols, drop = FALSE]
  )
  
  wide$is_unclassified <- (
    wide$phylum == "Unclassified"
  )
  
  wide$is_other_phylum <- (
    wide$phylum == "Other"
  )
  
  wide$is_other_genus <- (
    wide$genus == "Other"
  )
  
  wide <- wide[
    order(
      wide$is_unclassified,
      wide$is_other_phylum,
      wide$is_other_genus,
      -wide$mean_abundance
    ),
  ]
  
  
  # Remove helper columns
  
  wide$mean_abundance <- NULL
  wide$is_unclassified <- NULL
  wide$is_other_phylum <- NULL
  wide$is_other_genus <- NULL
  
  rownames(wide) <- NULL
  
  return(wide)
}


#run
bracken_genus_phylum <- process_bracken_phylum(
  bracken_file = bracken_genus_file,
  threshold = 10,
  max_genera_for_other = 2,
  include_unclassified = FALSE
)

# optional sanity check
colSums(bracken_genus_phylum[, -c(1:3)])


# --- plot taxonomic profiles ---


# =========================================================
# FIXED ABUNDANCE-BASED ORDERING
# =========================================================

sample_cols <- setdiff(
  colnames(bracken_genus_phylum),
  c("name_mpa", "phylum", "genus")
)


# ---------------------------------------------------------
# PHYLUM ORDER
# ---------------------------------------------------------

phylum_order <- bracken_genus_phylum %>%
  group_by(phylum) %>%
  summarise(
    mean_abundance = mean(
      rowSums(
        across(all_of(sample_cols))
      ),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  filter(
    !phylum %in% c("Other", "Unclassified")
  ) %>%
  arrange(
    desc(mean_abundance)
  ) %>%
  pull(phylum)


phylum_levels <- c(
  phylum_order,
  "Other",
  "Unclassified"
)


# ---------------------------------------------------------
# GENUS ORDER WITHIN EACH PHYLUM
# ---------------------------------------------------------

genus_order <- bracken_genus_phylum %>%
  group_by(phylum, genus) %>%
  summarise(
    mean_abundance = mean(
      rowSums(
        across(all_of(sample_cols))
      ),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  
  filter(
    !genus %in% c("Other", "Unclassified")
  ) %>%
  
  arrange(
    match(phylum, phylum_levels),
    desc(mean_abundance)
  ) %>%
  
  group_by(phylum) %>%
  mutate(
    genus_order = row_number()
  ) %>%
  ungroup()


# ---------------------------------------------------------
# ADD "Other" GENUS TO EVERY PHYLUM
# ---------------------------------------------------------

other_genus <- bracken_genus_phylum %>%
  distinct(phylum) %>%
  filter(
    phylum != "Unclassified"
  ) %>%
  transmute(
    phylum,
    genus = "Other",
    genus_order = 9998
  )


# ---------------------------------------------------------
# ADD UNCLASSIFIED
# ---------------------------------------------------------

unclassified <- data.frame(
  phylum = "Unclassified",
  genus = "Unclassified",
  genus_order = 9999
)


# Combine genus ordering
genus_order_table <- bind_rows(
  genus_order %>%
    select(phylum, genus, genus_order),
  other_genus,
  unclassified
)


# ---------------------------------------------------------
# PIVOT TO LONG
# ---------------------------------------------------------

bracken_genus_phylum_long <- bracken_genus_phylum %>%
  pivot_longer(
    cols = all_of(sample_cols),
    names_to = "Sample",
    values_to = "Abundance"
  ) %>%
  
  mutate(
    Abundance = Abundance * 100
  ) %>%
  
  left_join(
    genus_order_table,
    by = c("phylum", "genus")
  ) %>%
  
  arrange(
    Sample,
    match(phylum, phylum_levels),
    genus_order
  ) %>%
  
  select(
    Sample,
    phylum,
    genus,
    name_mpa,
    Abundance
  )


#ADD PHYLUM|||GENUS COLUMN FOR PLOTTING
bracken_genus_phylum_long <- bracken_genus_phylum_long %>%
  mutate(
    phylum_genus = paste(phylum, genus, sep = "|||")
  )

bracken_genus_phylum_long <- bracken_genus_phylum_long %>%
  mutate(
    phylum_genus = factor(
      phylum_genus,
      levels = unique(phylum_genus)
    )
  )



#############################################################################
#CREATE CUSTOM COLOUR PALETTE - DIFFERENT SHADES FOR EACH GENUS WITHIN PHYLUM
#############################################################################

phylum_colours <- list(
  Pseudomonadota = c(
    light = "#D6EAF8",
    dark  = "#005A9C"
  ),
  
  Actinomycetota = c(
    light = "#E8DDF5",
    dark  = "#6A1B9A"
  ),
  
  Bacteroidota = c(
    light = "#D9F0E3",
    dark  = "#008A4B"
  ),
  
  Bacillota = c(
    light = "#FADBD8",
    dark  = "#B03A2E"
  ),
  
  Other = c(
    light = "#E0E0E0",
    dark  = "#666666"
  )
)



genus_colours <- c()

for (p in names(phylum_colours)) {
  
  # Get genera in their existing order
  genera <- bracken_genus_phylum_long %>%
    filter(phylum == p) %>%
    distinct(genus) %>%
    pull(genus)
  
  n <- length(genera)
  
  # Generate gradient
  colours <- colorRampPalette(
    c(
      phylum_colours[[p]]["dark"],
      phylum_colours[[p]]["light"]
    )
  )(n)
  
  # Name colours using phylum + genus
  names(colours) <- paste(
    p,
    genera,
    sep = "|||"
  )
  
  genus_colours <- c(
    genus_colours,
    colours
  )
}


#add unclassified
genus_colours["Unclassified|||Unclassified"] <- "#BDBDBD"




#add Env_plot_short to bracken_genus_phylum_long
bracken_genus_phylum_long <- bracken_genus_phylum_long %>%
  left_join(
    meta %>% select(Sample, Env_plot_short),
    by = "Sample"
  )



taxonomic_profiles <- ggplot(
  bracken_genus_phylum_long,
  aes(
    x = Sample,
    y = Abundance,
    fill = phylum_genus
  )
) +
  geom_bar(
    stat = "identity",
    width = 1,
    colour = NA,
    linewidth = 0.5
  ) +
  
  facet_grid(
    . ~ Env_plot_short,
    scales = "free_x",
    space = "free_x"
  ) +
  
  scale_fill_manual(
    values = genus_colours
  ) +
  
  labs(
    x = "Sample",
    y = "Relative abundance (%)",
    fill = "Genus"
  ) +
  
  scale_y_continuous(
    expand = c(0, 0),
    breaks = seq(0, 100, by = 20),
    minor_breaks = seq(0, 100, by = 5)
  ) +
  
  guides(
    x = guide_axis(minor.ticks = TRUE)
  ) +
  
  theme_minimal(base_size = 18) +
  theme(
    panel.grid.major = element_blank(),  # remove major grid lines
    panel.grid.minor = element_blank(),  # remove minor grid lines
    panel.background = element_blank(),  # remove panel background
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13, face = "bold"),
    legend.title = element_text(face = "bold", size = 13),
    legend.text = element_text(size = 12, face = "italic"),
    axis.ticks.x.bottom = element_line(linewidth = 0.6),
    axis.text.x = element_text(angle = 90,
                               hjust = 1,
                               vjust = 0.5,
                               size = 7
    ),
    # plot.title = element_text(face = "bold", size = 14),
    axis.line = element_blank(),
    axis.ticks.y = element_blank(),
    # Box around each environment
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),
    # Environment title
    strip.background = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.8
    ),
    strip.text = element_text(
      size = 12,
      face = "bold",
      margin = margin(t = 1, b = 2)
    ), 
    panel.spacing.x = unit(0.4, "lines")
  )


taxonomic_profiles_nolegend <- taxonomic_profiles + theme(legend.position = "none")





#  █████  ██████   ██████  ███████                                 
# ██   ██ ██   ██ ██       ██                                      
# ███████ ██████  ██   ███ ███████                                 
# ██   ██ ██   ██ ██    ██      ██                                 
# ██   ██ ██   ██  ██████  ███████                                 
# 
# 
# ██████  ██ ██    ██ ███████ ██████  ███████ ██ ████████ ██    ██ 
# ██   ██ ██ ██    ██ ██      ██   ██ ██      ██    ██     ██  ██  
# ██   ██ ██ ██    ██ █████   ██████  ███████ ██    ██      ████   
# ██   ██ ██  ██  ██  ██      ██   ██      ██ ██    ██       ██    
# ██████  ██   ████   ███████ ██   ██ ███████ ██    ██       ██    



##############################
#---- load ARGs rgi data ----
##############################

#load all RGI result files
ARGs_files <- list.files(
  ARG_files_directory,
  pattern="gene_mapping_data.txt",
  full.names=TRUE
)

#combine into one dataframe
ARGs_all_rgi <- map_dfr(ARGs_files, function(f){
  
  sample <- basename(f) %>%
    str_remove("_rgi.gene_mapping_data.txt")
  
  read_tsv(f, show_col_types = FALSE) %>%
    mutate(sample = sample)
  
})


#calculate RPKM (10 million reads/sample as we rarefied to 5 million paired reads)
ARGs_all_rgi <- ARGs_all_rgi %>%
  mutate(
    RPKM =
      (`All Mapped Reads` * 1e9) /
      (`Reference Length` * 10000000)
  )

# #if not rarefying, get total read numbers and join to table
# total_reads <- read.csv("ARGs/total_reads.csv")
# 
# ARGs_all_rgi <- ARGs_all_rgi %>%
#   left_join(total_reads, by = c("sample" = "sample_name"))
# 
# #then calculate RPKM using total reads
# ARGs_all_rgi <- ARGs_all_rgi %>%
#   mutate(
#     RPKM =
#       (`All Mapped Reads` * 1e9) /
#       (`Reference Length` * total_reads)
#   )
# 
# write.csv(
#   ARGs_all_rgi,
#   "../../ARGs/ARGs_all_rgi_RPKM.csv",
#   row.names = FALSE
# )

# ---- total ARG burden per sample ----
ARG_burden <- ARGs_all_rgi |>
  group_by(sample) |>
  summarise(
    total_ARG_RPKM = sum(RPKM, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(
    meta,
    by = c("sample" = "Sample")
  )

#plot ARG burden:
(ARG_burden_plot <- ggplot(ARG_burden, aes(x = Env_plot_short,
                                           y = total_ARG_RPKM,
                                           fill = Env_plot,
                                           colour = Env_plot)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    geom_jitter(aes(shape = ShapeGroup,
                    colour = Env_plot),
                width = 0.2, 
                size = 3, 
                alpha = 0.8) +
    geom_vline(
      xintercept = 5,
      linetype = "dotted",
      linewidth = 0.8,
      alpha = 0.3
    ) +
    labs(
      title = "ARG burden",
      x = "Environment",
      y = "Total ARG abundance (RPKM)",
      colour = "Microbiome",
      fill = "Microbiome"
    ) +
    scale_x_discrete(
      drop = FALSE,
      limits = c(
        "S", "CH", "CO", "KO",
        "",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      ),
      breaks = c(
        "S", "CH", "CO", "KO",
        "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW"
      )
    ) +
    scale_y_log10() +
    scale_colour_manual(values = c(env_cols, sink_cols)) +
    scale_fill_manual(values = c(env_cols, sink_cols)) +
    scale_shape_manual(
      values = c(
        "Other" = 16,
        "MyStudy" = 17
      )
    ) +
    theme_minimal(base_size = 18) +
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.8
      ),
      panel.grid.major = element_blank(),  # remove major grid lines
      panel.grid.minor = element_blank(),  # remove minor grid lines
      panel.background = element_blank(),  # remove panel background
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 13, face = "bold"),
      legend.title = element_text(face = "bold", size = 13),
      legend.text = element_text(size = 12),
      axis.ticks.x.bottom = element_line(),
      plot.title = element_text(face = "bold", size = 14)
    ))



#make full_resistome including all drug classes (except NA - mainly accessory efflux components)
ARGs_full_resistome <- ARGs_all_rgi %>%
  filter(!is.na(`Drug Class`),
         `Drug Class` != "NA")

#split drug classes (separated by ;) - each ARG-clas combination becomes its own row
ARGs_drug_class_full_df <- ARGs_full_resistome %>%
  separate_rows(`Drug Class`, sep=";") %>%
  mutate(`Drug Class` = str_trim(`Drug Class`))


#aggregate by drug class 
ARGs_drug_class_full_summary <- ARGs_drug_class_full_df %>%
  group_by(sample, `Drug Class`) %>%
  summarise(
    total_RPKM = sum(RPKM, na.rm=TRUE),
    .groups="drop"
  )

#pivot wider
ARGs_drug_class_full_matrix <- ARGs_drug_class_full_summary %>%
  pivot_wider(
    names_from = `Drug Class`,
    values_from = total_RPKM,
    values_fill = 0
  )



##############################
#---- family level matrix ----
##############################

#group by AMR gene family instead of drug class
ARGs_family_summary <- ARGs_all_rgi %>%
  filter(
    !is.na(`AMR Gene Family`),
    `AMR Gene Family` != "NA"
  ) %>%
  group_by(sample, `AMR Gene Family`) %>%
  summarise(
    total_RPKM = sum(RPKM, na.rm=TRUE),
    .groups = "drop"
  )

#pivot wider
ARGs_family_matrix <- ARGs_family_summary %>%
  pivot_wider(
    names_from = `AMR Gene Family`,
    values_from = total_RPKM,
    values_fill = 0
  )

#convert each each sample to relative abundance 
ARGs_family_rel <- ARGs_family_matrix %>%
  column_to_rownames("sample") %>%
  decostand(method = "total")


###################################
#------------diversity analysis----
###################################

# ---- Run beta ----
ARGs_bray_curtis <- run_beta(
  vegdist(ARGs_family_rel, method = "bray"), 
  meta, 
  "Bray-Curtis (ARGs)"
)

ARGs_bray_curtis_plot <- ARGs_bray_curtis$plot

#ALPHDA DIVERSITY OF ARGS
ARGs_shannon <- diversity(ARGs_family_rel, index = "shannon")
ARGs_richness <- specnumber(ARGs_family_rel)

ARGs_df_alpha <- data.frame(
  Sample = rownames(ARGs_family_rel),
  richness = ARGs_richness,
  shannon = ARGs_shannon
)

ARGs_alpha_df <- merge(ARGs_df_alpha, meta, by = "Sample")

(ARGs_shannon_plot <- plot_alpha(ARGs_alpha_df, "shannon", "Shannon diversity (ARGs)", "Shannon diversity index"))
(ARGs_richness_plot <- plot_alpha(ARGs_alpha_df, "richness", "ARG-family richness", "ARG family richness"))

# ---------------------------------
# ALPHA DIVERSITY STATISTICS
# ---------------------------------


# Make sure Env_plot is a factor
ARGs_alpha_df$Env_plot <- factor(ARGs_alpha_df$Env_plot)

# Check group sizes
table(ARGs_alpha_df$Env_plot)


# -----------------------------
# ARG RICHNESS
# -----------------------------

ARG_richness_model <- lm(richness ~ Env_plot, data = ARGs_alpha_df)

# Overall test for effect of microbiome environment
anova(ARG_richness_model)

# Estimated marginal means
ARG_richness_emmeans <- emmeans(
  ARG_richness_model,
  ~ Env_plot
)

# All pairwise comparisons, Tukey-adjusted
ARG_richness_pairs <- pairs(
  ARG_richness_emmeans,
  adjust = "tukey"
)

# View results
ARG_richness_pairs


# -----------------------------
# ARG_burden
# -----------------------------

# Make sure Env_plot is a factor
ARG_burden$Env_plot <- factor(ARG_burden$Env_plot)

# Check group sizes
table(ARG_burden$Env_plot)


ARG_burden_model <- lm(log10(total_ARG_RPKM) ~ Env_plot, data = ARG_burden) ## JH MOD HERE

# Overall test for effect of microbiome environment
anova(ARG_burden_model)

# Estimated marginal means
ARG_burden_emmeans <- emmeans(
  ARG_burden_model,
  ~ Env_plot
)

# All pairwise comparisons, Tukey-adjusted
ARG_burden_pairs <- pairs(
  ARG_burden_emmeans,
  adjust = "tukey"
)

# View results
ARG_burden_pairs


#------
#save results as table

# Convert to data frames
ARG_richness_pairs_df <- as.data.frame(ARG_richness_pairs)
ARG_burden_pairs_df  <- as.data.frame(ARG_burden_pairs)

ARG_richness_emmeans_df <- as.data.frame(ARG_richness_emmeans)
ARG_burden_emmeans_df  <- as.data.frame(ARG_burden_emmeans)



##########################
#repeat with sinks grouped as one 

# Make sure Env is a factor
ARGs_alpha_df$Env <- factor(ARGs_alpha_df$Env)

# Check group sizes
table(ARGs_alpha_df$Env)


# -----------------------------
# SPECIES RICHNESS
# -----------------------------

ARG_richness_model_groupedsinks <- lm(richness ~ Env, data = ARGs_alpha_df)

# Overall test for effect of microbiome environment
anova(ARG_richness_model_groupedsinks)

# Estimated marginal means
ARG_richness_emmeans_groupedsinks <- emmeans(
  ARG_richness_model_groupedsinks,
  ~ Env
)

# All pairwise comparisons, Tukey-adjusted
ARG_richness_pairs_groupedsinks <- pairs(
  ARG_richness_emmeans_groupedsinks,
  adjust = "tukey"
)

# View results
ARG_richness_pairs_groupedsinks


# -----------------------------
# ARG burden
# -----------------------------
# Make sure Env is a factor
ARG_burden$Env <- factor(ARG_burden$Env)

# Check group sizes
table(ARG_burden$Env)

ARG_burden_model_groupedsinks <- lm(log10(total_ARG_RPKM) ~ Env, data = ARG_burden) ## JH MOD HERE

# Overall test for effect of microbiome environment
anova(ARG_burden_model_groupedsinks)

# Estimated marginal means
ARG_burden_emmeans_groupedsinks <- emmeans(
  ARG_burden_model_groupedsinks,
  ~ Env
)

# All pairwise comparisons, Tukey-adjusted
ARG_burden_pairs_groupedsinks <- pairs(
  ARG_burden_emmeans_groupedsinks,
  adjust = "tukey"
)

# View results
ARG_burden_pairs_groupedsinks


#------
#save results as table

# Convert to data frames
ARG_richness_pairs_groupedsinks_df <- as.data.frame(ARG_richness_pairs_groupedsinks)
ARG_burden_pairs_groupedsinks_df  <- as.data.frame(ARG_burden_pairs_groupedsinks)

ARG_richness_emmeans_groupedsinks_df <- as.data.frame(ARG_richness_emmeans_groupedsinks)
ARG_burden_emmeans_groupedsinks_df  <- as.data.frame(ARG_burden_emmeans_groupedsinks)



# ██    ██ ██ ███████ ██    ██  █████  ██      ██ ███████  █████  ████████ ██  ██████  ███    ██ 
# ██    ██ ██ ██      ██    ██ ██   ██ ██      ██ ██      ██   ██    ██    ██ ██    ██ ████   ██ 
# ██    ██ ██ ███████ ██    ██ ███████ ██      ██ ███████ ███████    ██    ██ ██    ██ ██ ██  ██ 
#  ██  ██  ██      ██ ██    ██ ██   ██ ██      ██      ██ ██   ██    ██    ██ ██    ██ ██  ██ ██ 
#   ████   ██ ███████  ██████  ██   ██ ███████ ██ ███████ ██   ██    ██    ██  ██████  ██   ████ 


#for making panel figure:
#combine plots
richness_nolegend <- richness_plot + theme(legend.position = "none")
shannon_nolegend <- shannon_plot + theme(legend.position = "none")
bray_curtis_nolegend <- bray_curtis_plot + theme(legend.position = "none")
ARG_burden_nolegend <- ARG_burden_plot + theme(legend.position = "none")
ARGs_richness_nolegend <- ARGs_richness_plot + theme(legend.position = "none")
ARGs_shannon_nolegend <- ARGs_shannon_plot + theme(legend.position = "none")
ARGs_bray_curtis_nolegend <- ARGs_bray_curtis_plot + theme(legend.position = "none")
wunifrac_nolegend <- wunifrac_plot + theme(legend.position = "none")
uunifrac_nolegend <- uunifrac_plot + theme(legend.position = "none")
classification_nolegend <- classification_plot + theme(legend.position = "none")
taxonomic_profiles_nolegend <- taxonomic_profiles + theme(legend.position = "none")
taxonomic_profiles_legend <- get_legend(taxonomic_profiles)
richness_legend <- get_legend(richness_plot)


bray_sinks #export 7.95x5.7, landscape

#for rarafied data:
layout <- "
AAAAAAAAAAAA
AAAAAAAAAAAA
########BBBB
########BBBB
JJJJCCCCDDDD
JJJJCCCCDDDD
EEEEFFFF####
EEEEFFFF####
GGGGGGGGHHHH
GGGGGGGGHHHH
#####I######
"
taxonomic_profiles_nolegend + classification_nolegend + richness_nolegend + 
  shannon_nolegend + bray_curtis_nolegend + uunifrac_nolegend + 
  taxonomic_profiles_legend + richness_legend + plot_spacer() + classification_nolegend +
  plot_layout(design=layout)
#export as PDF 30.5x17 inches, portrait



#for nonrarefied data figure
layout2 <- "
AAAABBBBCCCC
AAAABBBBCCCC
DDDDEEEE####
DDDDEEEE####
"

richness_nolegend + shannon_nolegend + bray_curtis_nolegend + uunifrac_nolegend + 
  richness_legend +
  plot_layout(design=layout2)
#export as PDF 11.6x16.6 inches, landscape




#ARG figure
ARG_burden_nolegend + ARGs_richness_nolegend + plot_spacer()
  #export as PDF 16x5.85 inches, landscape
