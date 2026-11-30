library(RColorBrewer)
library(ggplot2)
library(dplyr)
library(tidyr)
library(tibble)
library(ggnewscale)
library(egg)
library(grid)
library(gridExtra)
# (optional) set working directory to directory of this R script:
# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#R script to generate ANI heatmaps for chromosomes and plasmids of all isolates

#_________________________________________________________________
#_________________________________________________________________
#_________________________________________________________________

#make custom colour scheme for heatmaps 
custom5 <- c(
  "#FFFFFF",  "#FE47BB", "#AC3CDE"
)

breaksList = seq(95, 100, by = 0.1)
customcolour <- colorRampPalette(custom5)(length(breaksList))


#_________________________________________________________________
#_________________________________________________________________
#_________________________________________________________________


#_________________________________________________________________
# Chromosome ANI heatmap
#_________________________________________________________________

ani_heatmap_chrom <- read.csv(
  file = "heatmap_ani_chrom-class.csv",
  header = TRUE,
  row.names = 1,
  check.names = FALSE
)

# Copy matrix
mat_chrom <- as.matrix(ani_heatmap_chrom)
mode(mat_chrom) <- "numeric"

# Remove self-hits from consideration
diag(mat_chrom) <- NA

# Find contigs with at least one ANI > 98 to another contig
keep_chrom <- apply(mat_chrom, 1, function(x) any(x > 98, na.rm = TRUE))

# Subset rows and columns
ani_heatmap_chrom_filtered <- ani_heatmap_chrom[keep_chrom, keep_chrom]

# Hierarchical clustering
d_chrom <- dist(ani_heatmap_chrom_filtered, method = "euclidean")
hc_chrom <- hclust(d_chrom, method = "complete")

ord_chrom <- hc_chrom$order
mat_sym_chrom <- ani_heatmap_chrom_filtered[ord_chrom, ord_chrom]


# Extract sink number (everything before first -)
sink_chrom <- sub("-.*", "", rownames(mat_sym_chrom))
sink_chrom <- as.factor(sink_chrom)


# Shared sink colours (based on all 16 chromosome sinks)
sink_levels <- sort(unique(as.character(sink_chrom)))

sink_colours <- setNames(
  colorRampPalette(brewer.pal(11, "Spectral"))(length(sink_levels)),
  sink_levels
)


n_chrom <- nrow(mat_sym_chrom)


# Convert matrix to long format
heatmap_df_chrom <- as.data.frame(mat_sym_chrom) %>%
  rownames_to_column("Row") %>%
  pivot_longer(
    cols = -Row,
    names_to = "Column",
    values_to = "ANI"
  )

heatmap_df_chrom$Row <- factor(
  heatmap_df_chrom$Row,
  levels = rev(rownames(mat_sym_chrom))
)

heatmap_df_chrom$Column <- factor(
  heatmap_df_chrom$Column,
  levels = colnames(mat_sym_chrom)
)


# Annotation dataframe
annotation_df_chrom <- data.frame(
  Taxon = rownames(mat_sym_chrom),
  Sink = sink_chrom
)

annotation_df_chrom$Row <- factor(
  annotation_df_chrom$Taxon,
  levels = rev(rownames(mat_sym_chrom))
)

annotation_df_chrom$Column <- factor(
  annotation_df_chrom$Taxon,
  levels = colnames(mat_sym_chrom)
)


bordercolour_chrom <- "grey80"



# Plot heatmap

chrom_heatmap <- ggplot() +
    
    # Main heatmap
    geom_tile(
      data = heatmap_df_chrom,
      aes(x = Column, y = Row, fill = ANI),
      colour = bordercolour_chrom,
      linewidth = 0.25
    ) +
    
    scale_fill_gradientn(
      colours = customcolour,
      limits = c(95, 100),
      oob = scales::squish,
      na.value = "white",
      name = "ANI",
      guide = guide_colourbar(order = 1)
    ) +
    
    # Separate fill scale for sink
    ggnewscale::new_scale_fill() +
    
    # Row sink annotation
    geom_tile(
      data = annotation_df_chrom,
      aes(x = -0.5, y = Row, fill = Sink),
      width = 1,
      colour = bordercolour_chrom,
      linewidth = 0.25
    ) +
    
    # Column sink annotation
    geom_tile(
      data = annotation_df_chrom,
      aes(x = Column, y = -0.5, fill = Sink),
      height = 1,
      colour = bordercolour_chrom,
      linewidth = 0.25
    ) +
    
    scale_fill_manual(
      values = sink_colours,
      name = "Sink",
      guide = guide_legend(order = 2)
    ) +
    
    # Column labels: remove everything after first _
    scale_x_discrete(
      position = "bottom",
      labels = function(x) sub("_.*", "", x),
      expand = c(0, 0)
    ) +
    
    # Row labels: retain full names
    scale_y_discrete(
      labels = function(x) {
        lapply(x, function(label) {
          parts <- strsplit(label, "_")[[1]]
          bquote(.(parts[1])~italic(.(paste(parts[-1], collapse = " "))))
        })
      },
      expand = c(0, 0)
    ) +
    
    coord_cartesian(
      xlim = c(-1, n_chrom + 0.5),
      ylim = c(-1, n_chrom + 0.5),
      clip = "off"
    ) +
    
    theme_minimal() +
    
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 8,
        colour = "black"
      ),
      
      axis.text.y = element_text(
        size = 8,
        colour = "black"
      ),
      
      axis.ticks = element_blank(),
      
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      
      plot.margin = margin(5, 5, 5, 5)
    )








#_________________________________________________________________
# Plasmids ANI heatmap
#_________________________________________________________________


ani_heatmap_plas <- read.csv(file="heatmap_ani_plas-class-ordered.csv",
                             header=TRUE, row.names=1, check.names=FALSE)

# Copy matrix
mat <- as.matrix(ani_heatmap_plas)
mode(mat) <- "numeric"

# Remove self-hits from consideration
diag(mat) <- NA

# Find contigs with at least one ANI > 98 to another contig
keep <- apply(mat, 1, function(x) any(x > 98, na.rm = TRUE))

# Subset rows and columns
ani_heatmap_plas_filtered <- ani_heatmap_plas[keep, keep]

d <- dist(ani_heatmap_plas_filtered, method = "euclidean")
hc <- hclust(d, method = "complete")

ord <- hc$order
mat_sym <- ani_heatmap_plas_filtered[ord, ord]


# Extract taxon
taxon <- sub(".*--", "", rownames(mat_sym))

# Extract genus
genus <- sub("_.*", "", taxon)
genus <- as.factor(genus)

# Extract sink number (everything before first -)
sink <- sub("-.*", "", rownames(mat_sym))
sink <- as.factor(sink)


# Annotation dataframe
annotation_row <- data.frame(
  Genus = genus,
  Sink = sink
)
rownames(annotation_row) <- rownames(mat_sym)


# Genus colours
n_genus <- length(unique(genus))


pal <-  brewer.pal(6, "YlGnBu")

ann_colors <- list(
  Genus = setNames(pal, levels(genus))
)


n <- nrow(mat_sym)

# Convert matrix to long format
heatmap_df <- as.data.frame(mat_sym) %>%
  rownames_to_column("Row") %>%
  pivot_longer(
    cols = -Row,
    names_to = "Column",
    values_to = "ANI"
  )

heatmap_df$Row <- factor(
  heatmap_df$Row,
  levels = rev(rownames(mat_sym))
)

heatmap_df$Column <- factor(
  heatmap_df$Column,
  levels = colnames(mat_sym)
)


# Annotation dataframe
annotation_df <- data.frame(
  Taxon = rownames(mat_sym),
  Genus = genus,
  Sink = sink
)

annotation_df$Row <- factor(
  annotation_df$Taxon,
  levels = rev(rownames(mat_sym))
)

annotation_df$Column <- factor(
  annotation_df$Taxon,
  levels = colnames(mat_sym)
)

bordercolour <- "grey80"

# Heatmap
plas_heatmap <- ggplot() +
    
    # Main heatmap
    geom_tile(
      data = heatmap_df,
      aes(x = Column, y = Row, fill = ANI),
      colour = bordercolour,
      linewidth = 0.25
    ) +
    
    scale_fill_gradientn(
      colours = customcolour,
      limits = c(95, 100),
      oob = scales::squish,
      na.value = "white",
      name = "ANI",
      guide = guide_colourbar(order = 1)
    ) +
    
    # Separate fill scale for genus
    ggnewscale::new_scale_fill() +
    
    # Row genus annotation
    geom_tile(
      data = annotation_df,
      aes(x = -0.5, y = Row, fill = Genus),
      width = 1,
      colour = bordercolour,
      linewidth = 0.25
    ) +
    
    # Column genus annotation
    geom_tile(
      data = annotation_df,
      aes(x = Column, y = -0.5, fill = Genus),
      height = 1,
      colour = bordercolour,
      linewidth = 0.25
    ) +
    
    scale_fill_manual(
      values = ann_colors$Genus,
      name = "Genus",
      guide = guide_legend(order = 2)
    ) +
    
    # Separate fill scale for sink
    ggnewscale::new_scale_fill() +
    
    # Row sink annotation
    geom_tile(
      data = annotation_df,
      aes(x = -1.5, y = Row, fill = Sink),
      width = 1,
      colour = bordercolour,
      linewidth = 0.25
    ) +
    
    # Column sink annotation
    geom_tile(
      data = annotation_df,
      aes(x = Column, y = -1.5, fill = Sink),
      height = 1,
      colour = bordercolour,
      linewidth = 0.25
    ) +
    
    scale_fill_manual(
      values = sink_colours,
      name = "Sink",
      guide = guide_legend(order = 2)
    ) +
    scale_x_discrete(
      position = "bottom",
      labels = function(x) sub("--.*", "", x),
      expand = c(0, 0)
    ) +
    
    scale_y_discrete(
      labels = function(x) sub("--.*", "", x),
      expand = c(0, 0)
    ) +
    
    
    coord_cartesian(
      xlim = c(-2, n + 0.5),
      ylim = c(-2, n + 0.5),
      clip = "off"
    ) +
    
    theme_minimal() +
    
    theme(
      panel.grid = element_blank(),
      axis.title = element_blank(),
      
      axis.text.x = element_text(
        angle = 90,
        hjust = 1,
        vjust = 0.5,
        size = 8,
        colour = "black"
      ),
      
      axis.text.y = element_text(
        size = 8,
        colour = "black"
      ),
      
      axis.ticks = element_blank(),
      
      legend.title = element_text(size = 8),
      legend.text = element_text(size = 8),
      
      plot.margin = margin(5, 5, 5, 5)
    )


#___________________________________________
# Plot together

cell_size <- unit(3, "mm")

chrom_heatmap_sized <- egg::set_panel_size(
  chrom_heatmap,
  width = cell_size * ncol(mat_sym_chrom),
  height = cell_size * nrow(mat_sym_chrom)
)

plas_heatmap_sized <- egg::set_panel_size(
  plas_heatmap,
  width = cell_size * ncol(mat_sym),
  height = cell_size * nrow(mat_sym)
)

gridExtra::grid.arrange(
  chrom_heatmap_sized,
  plas_heatmap_sized,
  ncol = 2
)

#export as PDF to use when creating final figure

