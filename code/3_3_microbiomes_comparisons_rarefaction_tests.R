# ---- Load packages ----
library(ggplot2)
library(tidyverse)
library(vegan)
library(ggh4x)
# (optional) set working directory to directory of this R script:
# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# R script to generate rarefaction curves from Bracken data of subsampled microbiome datasets
# to assess impact of sequencing depth on species richness in different types of microbiome

# ---- Load data ----
bracken <- read.delim("all_depths_bracken_species_merged-t10.tsv", check.names = FALSE)
meta <- read.delim("all_depths_metadata.txt")

# ---- Create short names for x-axis ----
meta$Sample <- as.character(meta$Sample)

meta$Env_short <- sub("-.*", "", meta$Sample)

# define order for x-axis
meta$Env_short <- factor(
  meta$Env_short,
  levels = c("S", 
             "BE", "HG", "HS", "FW", "MN", "PT", "RZ", "SL", "TS", "WW")
)

meta$Env <- factor(
  meta$Env,
  levels = c("HOSPITAL-SINK", 
             "BUILT-ENVIRONMENT", "HUMAN-GUT", "HUMAN-SKIN", "FRESHWATER", "MARINE", 
             "PEAT", "RHIZOSPHERE", "SOIL", "THERMAL-SPRING", "WWTP")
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
  paste0(as.character(meta$Env), "_", meta$SinkStudy),
  as.character(meta$Env)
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



# ------------------------------------
# Build abundance table (read counts)
# ------------------------------------
rownames(bracken) <- bracken$name

bracken_num <- bracken %>%
  select(ends_with("_num"))

colnames(bracken_num) <- gsub("_num$", "", colnames(bracken_num))

# transpose → samples x taxa
bracken_t <- t(bracken_num) %>% as.data.frame()
bracken_t[] <- lapply(bracken_t, as.numeric)

# match metadata order
bracken_t <- bracken_t[meta$file, ]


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
    file = rownames(community),
    richness = calc_richness,
    shannon = calc_shannon,
    simpson = calc_simpson,
    pielou = calc_pielou
  )
  
  merge(df, meta, by = "file")
}

alpha_diversity <- calc_alpha(bracken_t, meta)

# Add an additional facet containing all microbiomes


# plot richness over time
plot_alpha_rarefaction <- function(df, metric, title, ytitle) {
  df_all <- df %>%
    mutate(Env = "All microbiomes")
  
  df <- bind_rows(df, df_all) %>%
    mutate(Env = factor(
      Env,
      levels = c(levels(meta$Env), "All microbiomes")
    ))
  
  ggplot(df, aes_string(
  x = "Depth",
  y = metric,
  group="Sample",
  colour = "Env_plot",
  fill = "Env_plot"
)) +
  geom_line(alpha=0.3) +
  # stat_summary(aes(group=Env), fun.data = mean_se, geom = "ribbon", alpha = 0.2, colour = NA) +
  # stat_summary(aes(group=Env), fun=mean, geom="line", size=1) +
  scale_colour_manual(values = c(env_cols, sink_cols)) +
  scale_fill_manual(values = c(env_cols, sink_cols)) +
    facet_wrap(~Env, scales = "free") +
    facetted_pos_scales(
      x = list(
        Env == "HOSPITAL-SINK" ~ scale_x_continuous(
          limits = c(0, 75000000),
          labels = function(x) x / 1e6
        ),
        Env == "All microbiomes" ~ scale_x_continuous(
          limits = c(0, 70000000),
          labels = function(x) x / 1e6
        ),
        TRUE ~ scale_x_continuous(
          labels = function(x) x / 1e6
        )
      )
    ) +
 #  scale_x_continuous(
 #                    # limits = c(0, 20000000),
 #                     labels = function(x) x / 1e6
 # ) +
  labs(
    title = title,
    x = "Sequencing depth (millions of read pairs)",
    y = ytitle,
    colour = "Microbiome",
    fill = "Microbiome"
  ) +
    #add line at x = 5 million to show rarefaction depth used in analyses
    geom_vline(
      xintercept = 5000000,
      linetype = "dotted",
      linewidth = 0.8,
      alpha = 0.3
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
    plot.title = element_text(face = "bold", size = 14),
    legend.position = "none"
  )
}

# ---- Plot alpha ----
(rarefaction_richness <- plot_alpha_rarefaction(alpha_diversity, "richness", 
                                                "Species richness rarefaction curve", "Observed species richness"))

(rarefaction_shannon <- plot_alpha_rarefaction(alpha_diversity, "shannon", "Shannon diversity rarefaction curve", "Shannon diversity index"))


#export rarefaction_richnes 8.4x10, landscape


