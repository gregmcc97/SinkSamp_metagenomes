library(ggplot2)
library(tidyverse)
library(RColorBrewer)
library(patchwork)
library(cowplot)
# (optional) set working directory to directory of this R script:
# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

# R script to plot taxonomic profiles and ARG heatmaps from our metagenomic sink samples

#########################################################
#######################  KRAKEN  ########################
#########################################################

process_bracken <- function(bracken_file, stats_file, threshold = 5) {
  
  # ---------- load ----------
  bracken <- read.csv(bracken_file, sep = "\t", header = TRUE, check.names = FALSE)
  stats <- read.csv(stats_file, sep = "\t", header = TRUE)
  
  stats <- stats[, c("sample", "total", "unclassified")]
  
  # ---------- long format ----------
  num_cols <- grep("_num$", colnames(bracken), value = TRUE)
  
  long_list <- lapply(num_cols, function(col) {
    
    sample <- sub("_num$", "", col)
    
    data.frame(
      name = bracken$name,
      sample = sample,
      num = bracken[[col]],
      stringsAsFactors = FALSE
    )
  })
  
  long <- do.call(rbind, long_list)
  long$total <- stats$total[match(long$sample, stats$sample)]
  long$unclassified <- stats$unclassified[match(long$sample, stats$sample)]
  
  # ---------- true fraction ----------
  long$frac <- long$num / long$total
  
  # =========================================================
  # GLOBAL thresholding (collapse low-abundance taxa)
  # =========================================================
  
  max_abund <- aggregate(frac ~ name, data = long, max)
  
  keep_taxa <- max_abund$name[max_abund$frac >= (threshold / 100)]
  
  long$name <- ifelse(long$name %in% keep_taxa, long$name, "Other")
  
  # collapse after relabel
  long <- aggregate(
    frac ~ name + sample,
    data = long,
    sum
  )
  
  # ---------- wide format ----------
  wide <- reshape(
    long,
    timevar = "sample",
    idvar = "name",
    direction = "wide"
  )
  
  colnames(wide) <- sub("^frac\\.", "", colnames(wide))
  wide[is.na(wide)] <- 0
  
  # ---------- add Unclassified ----------
  unclassified <- data.frame(
    name = "Unclassified",
    t(stats$unclassified / stats$total),
    stringsAsFactors = FALSE
  )
  
  colnames(unclassified)[-1] <- stats$sample
  
  # ensure column alignment
  unclassified <- unclassified[, colnames(wide)]
  
  # ---------- combine ----------
  out <- rbind(wide, unclassified)
  
  # ---------- normalise first ----------
  out[,-1] <- sweep(out[,-1], 2, colSums(out[,-1]), "/")
  
  # ---------- compute ordering (exclude special rows) ----------
  special <- c("Other", "Unclassified")
  
  taxa_idx <- !out$name %in% special
  
  taxa_mean <- rowMeans(out[taxa_idx, -1])
  
  # order only "real" taxa
  ordered_taxa <- out[taxa_idx, ][order(taxa_mean, decreasing = TRUE), ]
  
  # extract specials
  special_rows <- out[out$name %in% special, ]
  
  # ensure consistent order of specials
  special_rows <- special_rows[match(special, special_rows$name), ]
  
  # ---------- recombine ----------
  out <- rbind(ordered_taxa, special_rows)
  
  return(out)
}

# ---------- run with threshold 3% for 'Other' grouping ----------
bracken_genus_true <- process_bracken(
  "bracken_genus_merged.tsv",
  "kraken_report_stats.tsv",
  threshold = 3
)


# --- plot taxonomic profiles ---

bracken_genus_long <- bracken_genus_true %>%
  mutate(name = factor(name, levels = name)) %>%
  pivot_longer(
    cols = -name,
    names_to = "Sink",
    values_to = "Abundance"
  ) %>%
  mutate(
    Sink = toupper(Sink), #rename sample to capitalise S
    Abundance = Abundance * 100 #convert fraction to percentage
  ) %>%
  arrange(Sink, name) %>%
  rename(Taxon = name) %>%
  select(Sink, Taxon, Abundance)

#reverse order for plotting
bracken_genus_long$Taxon <- factor(
  bracken_genus_long$Taxon,
  levels = rev(bracken_genus_true$name)
)


# make custom colour scheme
# get all taxa
bracken_taxa_list <- unique(bracken_genus_long$Taxon)

# Combine multiple brewer palettes into one vector
bracken_all_colours <- c(
  brewer.pal(8, "Set3"),
  brewer.pal(6, "Set1"),
  brewer.pal(6, "Pastel2"),
  brewer.pal(7, "Dark2")
)

# Automatically pick as many colours as needed
bracken_num_needed <- length(unique(bracken_taxa_list))
bracken_palette_colours <- bracken_all_colours[1:bracken_num_needed]

# assign names
names(bracken_palette_colours) <- bracken_taxa_list

# override Other and Unclassified
bracken_palette_colours["Other"] <- "grey"
bracken_palette_colours["Unclassified"] <- "darkgrey"


# get legend to show other and unclassified unitalicised:
bracken_taxa_levels <- levels(factor(bracken_genus_long$Taxon))

bracken_legend_labels <- setNames(
  ifelse(
    bracken_taxa_levels %in% c("Other", "Unclassified"),
    bracken_taxa_levels,
    paste0("italic('", bracken_taxa_levels, "')")
  ),
  bracken_taxa_levels
)

# plot
(bracken_genus_plot <- ggplot(bracken_genus_long, aes(x = Sink, y = Abundance, fill = Taxon)) +
  geom_bar(
    stat = "identity", 
    width = 0.9, 
    colour = NA, 
    linewidth = 0.5) +
  coord_flip() +
  labs(
    x = "Sink",
    y = "Relative abundance (%)",
    fill = "Genus"
  ) +
  scale_y_continuous(
    expand = c(0,0),
    breaks = seq(0, 100, by = 20),
    minor_breaks = seq(0, 100, by = 5)
  ) +
  scale_fill_manual(
    values = bracken_palette_colours,
    breaks = bracken_taxa_levels,
    labels = parse(text = bracken_legend_labels),
    guide = guide_legend(reverse = TRUE)
  ) +
  guides(
    x = guide_axis(minor.ticks = TRUE),
  ) +
  theme_minimal(base_size = 14) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 10, face = "bold"),
    axis.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(face = "bold"),
    legend.text = element_text(face = "italic"),
    # legend.text = element_text(size = 12),
    axis.ticks = element_line(linewidth = 0.7),
    axis.line = element_line(linewidth = 0.7),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank()
  )
)



#_________________________________________________________________
#_________________________________________________________________
#_________________________________________________________________


#####################
#### AMR heatmap ####
#####################

#heatmap with amr and stress resistance genes all seperated with different numbers

heatmap_table_amrfinderplus_trans <- read.csv(file="heatmap_table_amrfinderplus_trans.csv",header=TRUE,row.names = 1)


#reverse order for plotting
heatmap_table_amrfinderplus_trans <- heatmap_table_amrfinderplus_trans[order(rev(rownames(heatmap_table_amrfinderplus_trans))),]

#split for heatmap with amr, stress, virulence
heatmap_table_amrfinderplus_trans_AMR <- heatmap_table_amrfinderplus_trans[, grepl("AMR", colnames(heatmap_table_amrfinderplus_trans))]

heatmap_table_amrfinderplus_trans_stress <- heatmap_table_amrfinderplus_trans[, grepl("STRESS", colnames(heatmap_table_amrfinderplus_trans))]


#colours for sections
colourabsent <- c("#FFFFFF")
colouramr <- c("#f94040", "#ff8000", "#ffff51", "#005a00", 
               "#077e97", "#76069a", "#ffa0a0", "#ffc080", 
               "#e0f18e", "#a0ffa0", "#b4f8df", "#90bff9", "#8d8dff", 
               "#de8bf9", "#f7abe8", "#fa98c7", "#8E4C6C")
colourstress <- c("#61FF7E", "#355C1E", "#1A2E0F", "#AC2020")
colourstress_metal <- c("#B7B7B8", "#4357AD")

##########################################################



heatmap_AMR_long <- heatmap_table_amrfinderplus_trans_AMR %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Sink") %>%
  pivot_longer(
    cols = -Sink,
    names_to = "ARG",
    values_to = "Presence"
  ) %>%
  mutate(
    Sink = factor(Sink, levels = rownames(heatmap_table_amrfinderplus_trans_AMR))
  )

amr_colours <- c(
  "0" = colourabsent,
  setNames(colouramr, as.character(1:17))
) 


(heatmap_AMR_gg <- ggplot(
  heatmap_AMR_long,
  aes(x = ARG, y = Sink)
) +
    geom_tile(
      aes(fill = factor(Presence)),
      colour = "#808080",
      linewidth = 0.01
    ) +
    scale_fill_manual(
      values = amr_colours,
      guide = "none"
    ) +
    scale_y_discrete(
      limits = rev(rownames(heatmap_table_amrfinderplus_trans_AMR))
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      
      # sample names
      # axis.text.y = element_text(
      #   size = 12,
      #   face = "bold"
      # ),
      

      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      
      # no unnecessary axis titles
      axis.title = element_blank(),
      
      #remove y axis labels
     axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
)

## make stress heatmap too:
heatmap_stress_long <- heatmap_table_amrfinderplus_trans_stress %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Sink") %>%
  pivot_longer(
    cols = -Sink,
    names_to = "ARG",
    values_to = "Presence"
  ) %>%
  mutate(
    Sink = factor(
      Sink,
      levels = rownames(heatmap_table_amrfinderplus_trans_stress)
    )
  )

stress_colours <- c(
  "0" = colourabsent,
  setNames(
    colorRampPalette(colourstress)(4),
    as.character(18:21)
  ),
  setNames(
    colorRampPalette(colourstress_metal)(9),
    as.character(22:30)
  )
)

(heatmap_stress_gg <- ggplot(
  heatmap_stress_long,
  aes(x = ARG, y = Sink)
) +
    geom_tile(
      aes(fill = factor(Presence)),
      colour = "#808080",
      linewidth = 0.01
    ) +
    scale_fill_manual(
      values = stress_colours,
      guide = "none"
    ) +
    scale_y_discrete(
      limits = rev(rownames(heatmap_table_amrfinderplus_trans_stress))
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      
      # axis.text.y = element_text(
      #   size = 12,
      #   face = "bold"
      # ),
      axis.text.y = element_blank(),
      axis.ticks.x = element_blank(),
      axis.text.x = element_blank(),
      
      axis.title = element_blank(),
      axis.ticks.y = element_blank()
    )
)





#################
## make antibiotic presence absence table
antibiotic_presence <- read.csv(
  "antibiotic_presence.csv",
  row.names = 1,
  check.names = FALSE
)

# reverse row order for plotting
antibiotic_presence <- antibiotic_presence[
  rev(rownames(antibiotic_presence)),
]

antibiotic_long <- antibiotic_presence %>%
  as.data.frame() %>%
  tibble::rownames_to_column("Sink") %>%
  pivot_longer(
    cols = -Sink,
    names_to = "Antibiotic",
    values_to = "Presence"
  ) %>%
  mutate(
    Sink = factor(
      Sink,
      levels = rownames(antibiotic_presence)
    )
  )

#plot antibiotic heatmap
(heatmap_antibiotic_gg <- ggplot(
  antibiotic_long,
  aes(x = Antibiotic, y = Sink)
) +
    geom_tile(
      aes(fill = factor(Presence)),
      colour = "#808080",
      linewidth = 0.05
    ) +
    scale_fill_manual(
      values = c(
        "0" = "#FFFFFF",
        "1" = "#000000"
      ),
      guide = "none"
    ) +
    scale_x_discrete(labels = c(
      "Beta-lactams" = "B",
      "Tetracyclines" = "T",
      "Sulphonamides" = "S",
      "Quinolones" = "Q"
    )) +
    scale_y_discrete(
      limits = rev(rownames(antibiotic_presence))
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      # axis.text.y = element_text(
      #   size = 12,
      #   face = "bold"
      # ),
      axis.text.y = element_blank(),
      axis.text.x = element_text(
        angle = 0,
        size = 8,
        face = "bold"
      ),
      axis.ticks = element_blank(),
     axis.ticks.x = element_line(linewidth = 0.7),
     axis.ticks.length = unit(15, "pt"),
      axis.title = element_blank()
    )
)



######################
# add plasmid ARG/stress resistance genes stats too

plas_stats <- read.csv(
  "plas_stats.csv",
  check.names = FALSE
)

#reverse to match order
plas_stats <- plas_stats[
  rev(seq_len(nrow(plas_stats))),
]

#make plas stats heatmap
plas_stats_long <- plas_stats %>%
  select(Sink, prop_ARGs_in_plas, prop_stress_in_plas) %>%
  pivot_longer(
    cols = c(prop_ARGs_in_plas, prop_stress_in_plas),
    names_to = "Statistic",
    values_to = "Value"
  ) %>%
  mutate(
    Sink = factor(Sink, levels = rev(plas_stats$Sink)),
    Statistic = factor(
      Statistic,
      levels = c("prop_ARGs_in_plas", "prop_stress_in_plas"),
      labels = c("ARG", "Stress")
    )
  )

(plas_stats_gg <- ggplot(
  plas_stats_long,
  aes(x = Statistic, y = Sink)
) +
    geom_tile(
      aes(fill = Value),
      colour = "#808080",
      linewidth = 0.05
    ) +
    geom_text(
      aes(label = sprintf("%.1f%%", Value * 100)),
      size = 2
    ) +
    scale_fill_gradient(
      low = "#FFFFFF",
      high = "#F28E2B",
      limits = c(0, 1),
      name = NULL
    ) +
    scale_y_discrete(
      limits = rev(plas_stats$Sink)
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_minimal(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(
        size = 8,
        face = "bold"
      ),
      axis.ticks.x = element_blank(),
      axis.title = element_blank(),
      legend.position = "none"
    )
)


##########################################
#patchwork figures together to combine

#first need taxonomic profiles with no legend
(bracken_genus_plot_nolegend <- bracken_genus_plot + theme(legend.position = "none"))

#caculate columns in ARG heatmaps to adjust size in patchwork
n_amr <- ncol(heatmap_table_amrfinderplus_trans_AMR)
n_stress <- ncol(heatmap_table_amrfinderplus_trans_stress)

(combined_plot <-
    bracken_genus_plot_nolegend +
    heatmap_antibiotic_gg +
    heatmap_AMR_gg +
    heatmap_stress_gg +
    plas_stats_gg +
    plot_layout(
      widths = c(n_amr + n_stress + 100, 40, n_amr, n_stress,78)
    ))

#export 9x4.5" PDF

bracken_legend <- get_legend(bracken_genus_plot)

plot(bracken_legend)
#export 5x4" PDF and add legend to final figure

