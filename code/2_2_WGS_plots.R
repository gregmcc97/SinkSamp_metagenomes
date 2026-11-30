library(patchwork)
library(ggplot2)
library(ggnewscale)
library(tidyverse)
library(scales)
library(glue)
library(Biostrings)
library(ggtext)
# (optional) set working directory to directory of this R script:
# setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

#R script to generate WGS plots, showing topology of contigs with colour coded gene annotations and GC content

#################
# PLOT FUNCTION #
#################

#function to plot contigs
#contig plot files generated from the bash script should be in directory called contig_plots within the current working directory

plot_contig <- function(prefix,
                        file_dir = "./contig_plots",
                        window_scale = 750,
                        step_fraction = 5) {
  
  #---------------------------
  # FILE PATHS
  #---------------------------
  genes_file <- file.path(file_dir, paste0(prefix, ".tsv"))
  ann_file   <- file.path(file_dir, paste0(prefix, "_annotation.csv"))
  det_file   <- file.path(file_dir, paste0(prefix, "_details.csv"))
  fasta_file <- file.path(file_dir, paste0(prefix, ".fasta"))
  
  #---------------------------
  # LOAD DATA
  #---------------------------
  
  genes <- read.csv(genes_file, header=FALSE, skip=6, sep="\t",
                    col.names=c("molecule","type","start","end","strand",
                                "locus_tag","gene_name","product","dbxrefs"))
  
  annotations <- read.csv(ann_file,
                          header = FALSE,
                          col.names=c("locus_tag","annotation"))
  
  
  if(nrow(annotations) == 0) {
    genes_annotations <- genes
    genes_annotations$annotation <- NA
  } else {
    genes_annotations <- genes %>% left_join(annotations, by="locus_tag")
  }
  
  genes_annotations <- genes_annotations %>%
    mutate(annotation = replace_na(as.character(annotation), "OTHER")) %>%
    mutate(
      orientation = case_when(
        strand == "+" & annotation == "OTHER" ~ 0.9,
        strand == "-" & annotation == "OTHER" ~ -0.9,
        strand == "+" ~ 1,
        strand == "-" ~ -1,
        TRUE ~ 1
      )
    )
  
  
  contig_details <- read.csv(det_file,
                             header = FALSE,
                             col.names=c("name","length","classification",
                                         "sink","isolate","circular","new_name"))
  
  fasta <- readDNAStringSet(fasta_file)
  seq <- fasta[[1]]
  
  contig_len <- contig_details$length[1]
  
  #---------------------------
  # AUTO WINDOW + STEP SIZE
  #---------------------------
  WINDOW_SIZE <- round(contig_len / window_scale)
  STEP_SIZE <- round(WINDOW_SIZE / step_fraction)
  
  starts <- seq(1, length(seq) - WINDOW_SIZE, by = STEP_SIZE)
  
  #caclulate GC content and GC skew
  gc_df <- tibble(
    start = starts,
    end = starts + WINDOW_SIZE - 1
  ) %>%
    rowwise() %>%
    mutate(
      sequence = as.character(subseq(seq, start, end)),
      gc = letterFrequency(DNAString(sequence), "GC", as.prob = TRUE),
      G = letterFrequency(DNAString(sequence), "G", as.prob = TRUE),
      C = letterFrequency(DNAString(sequence), "C", as.prob = TRUE),
      gc_skew = (G - C) / (G + C)
    ) %>%
    ungroup()
  
  
  #calculate deviation from mean GC
  mean_gc <- mean(gc_df$gc)
  
  gc_df <- gc_df %>%
    mutate(
      gc_dev = gc - mean_gc,
      gc_sign = ifelse(gc_dev >= 0, "positive", "negative"),
      skew_sign = ifelse(gc_skew >= 0, "positive", "negative")
      
    )
  
  #---------------------------
  # CONTIG BREAKS AND AXIS LABELS
  #---------------------------
  
  if (contig_len > 1000000) {
    CONTIG_BREAKS = 500000
  } else if (contig_len > 500000) {
    CONTIG_BREAKS = 100000
  } else if (contig_len > 200000) {
    CONTIG_BREAKS = 50000
    
  } else if (contig_len > 100000) {
    CONTIG_BREAKS = 25000
  } else if (contig_len > 50000) {
    CONTIG_BREAKS = 10000
  } else if (contig_len > 20000) {
    CONTIG_BREAKS = 5000
  } else if (contig_len > 10000) {
    CONTIG_BREAKS = 2000
  } else if (contig_len > 5000) {
    CONTIG_BREAKS = 1000
  } else {
    CONTIG_BREAKS = 500
  }
  
  BREAKS=seq(CONTIG_BREAKS,contig_details$length,CONTIG_BREAKS)
  
  if (contig_details$length > 1000000) {
    LABELS=sapply(BREAKS, function(x) paste(as.character(x/1000000),"Mb"))
  } else if (contig_details$length > 1000) {
    LABELS=sapply(BREAKS, function(x) paste(as.character(x/1000),"kb"))
  } else {
    LABELS=sapply(BREAKS, function(x) paste(as.character(comma(x)),"bp"))
  }
  
  BREAKS=c(0,BREAKS)
  LABELS=c("0",LABELS)
  
  label_df <- tibble(
    pos = BREAKS,
  ) |>
    mutate(
      angle = 360 * pos / contig_details$length,
      angle_text = ifelse(angle > 90 & angle < 270, 180 - angle, 360 - angle),
      hjust = 0.5
    )
  
  
  #---------------------------
  # SPECIFY COLOURS
  #---------------------------
  COLOUR_MAP = c("ARG"="#FF9B70",
                 "STRESS-BIOCIDE"="#60904c",
                 "STRESS-METAL"="#dec150",
                 "STRESS-HEAT"="#cc5557",
                 "CONJUGATION"="#454873",
                 "TRANSPOSASE"="#79CDCC",
                 "OTHER"="#E4DDDE")
  
  
  #SCALE CENTRE TEXT SIZE AND NUDGE DISTANCE
  text_scale <- function(len) {
    if (len > 5e6) return(6)
    if (len > 1e6) return(6)
    if (len > 2e5) return(4)
    return(3)
  }
  
  base_size <- text_scale(contig_details$length[1])
  
  nudge_scale <- function(len) {
    if (len > 5e6) return(1.6)
    if (len > 1e6) return(1.6)
    if (len > 2e5) return(2.4)
    return(2.4)
  }
  
  nudge_dist <- nudge_scale(contig_details$length[1])
  
  #---------------------------
  # PLOT
  #---------------------------
  if (contig_details$circular == "circular") {
    p <- #circular plot
      ggplot(genes_annotations) + 
      geom_rect(
        data = gc_df,
        aes(xmin = start, xmax = end,
            ymin = -3,
            ymax = -3 + (gc_dev * 4),
            fill = gc_sign),
        colour = NA
      ) +
      scale_fill_manual(values = c(positive = "#E48B9F",
                                   negative = "#BAD7F2")) +
      ggnewscale::new_scale_fill() +
      geom_rect(
        data = gc_df,
        aes(
          xmin = start,
          xmax = end,
          ymin = -5.5,
          ymax = -5.5 + (gc_skew * 3),
          fill = skew_sign),
        colour = NA) +
      scale_fill_manual(values = c(positive = "#B597D8", 
                                   negative = "#FFDA47")) +
      ggnewscale::new_scale_fill() +
      geom_rect(
        aes(xmin = start, xmax = end,
            ymin = 0,
            ymax = orientation,
            fill = annotation)
      ) +
      scale_fill_manual(values = COLOUR_MAP, name = "annotation") +
      scale_x_continuous(labels = LABELS, breaks = BREAKS) +
      scale_y_continuous(limits = c(-12, 1.6)) +
      geom_segment(data = contig_details,
                   aes(x = 0, xend = length, y = 0, yend = 0),
                   linewidth = 0.7, colour = "black") +
      geom_text(data = contig_details,
                aes(x = 0, y = -12, label = new_name),
                size = base_size, fontface = "bold", nudge_y = nudge_dist) +
      geom_text(data = contig_details,
                aes(x = 0, y = -12, label = glue("{comma(length)} bp")),
                size = base_size * 0.666, nudge_y = 0) +
      geom_text(
        data = label_df,
        aes(
          x = pos,
          y = 1.6,
          label = LABELS,
          angle = angle_text,
          hjust = hjust
        ),
        inherit.aes = FALSE,
        size = 3
      ) +
      coord_radial(expand = FALSE) +
      theme_void() +
      theme(
        axis.text.x = element_blank(),
        legend.position = "none"
      ) 
  } else {
    BREAKS_LINEAR=BREAKS[seq(1,length(BREAKS),by = 2)]
    LABELS_LINEAR=LABELS[seq(1,length(LABELS),by = 2)]
    p <- #plot linear
      ggplot(genes_annotations) + 
      geom_rect(
        data = gc_df,
        aes(
          xmin = start,
          xmax = end,
          ymin = -1.5,
          ymax = -1.5 + (gc_dev * 1.5),
          fill = gc_sign),
        colour = NA) +
      scale_fill_manual(values = c(positive = "#E48B9F", negative = "#BAD7F2")) +
      ggnewscale::new_scale_fill() +
      geom_rect(
        data = gc_df,
        aes(
          xmin = start,
          xmax = end,
          ymin = -2.5,
          ymax = -2.5 + (gc_skew * 1.2),
          fill = skew_sign),
        colour = NA) +
      scale_fill_manual(values = c(positive = "#B597D8", negative = "#FFDA47")) +
      ggnewscale::new_scale_fill() +
      geom_rect(
        aes(xmin = start, 
            xmax = end, ymin=0, ymax=orientation, fill = annotation)) +
      scale_y_continuous(limits=c(-3, 1.5)) +
      scale_x_continuous(label=LABELS_LINEAR, breaks=BREAKS_LINEAR, position = "top") +
      scale_fill_manual(name = "annotation", values=COLOUR_MAP) +
      geom_segment(data=contig_details, colour="black", linewidth=0.7, aes(x=0, xend=length, y=0, yend=0)) +
      geom_richtext(data=contig_details, size=5, aes(
        x = (length/2), y = 1.2, label=paste(
          paste("<b>",new_name,"</b>",sep = ""),", ",comma(length)," bp", sep = "")),
        fill = NA, label.colour = NA) +
      geom_text(data=data.frame(x=BREAKS_LINEAR, label=LABELS_LINEAR), 
                aes(x=x, y=-1, label=label), inherit.aes = FALSE) +
      theme_void() +
      theme(
        axis.ticks.theta = element_line(colour="grey20"),
        axis.ticks.length.theta = unit(6,"pt"),
        legend.position = "none",
        panel.background = element_rect(colour = "black", fill = NA, linewidth = 1))
  }
  
  return(p)
}



#plot Pseudomonas aeruginosa S03-02
contig1_S03.02_plot <- plot_contig("S03-02_contig1")
(S03.02_plot <- print(contig1_S03.02_plot))

#plot Aeromonas caviae S11-22
contig1_S11.22_plot <- plot_contig("S11-22_contig1")
contig2_S11.22_plot <- plot_contig("S11-22_contig2")

layout1 <- "
#AAAAAAA#BBBBC
#AAAAAAA#BBBBC
#AAAAAAA#BBBBC
"
(S11.22_plot <- contig1_S11.22_plot + 
    contig2_S11.22_plot + plot_spacer() + 
  plot_layout(design=layout1))



#plot Citrobacter freundii S12-29
contig1_S12.29_plot <- plot_contig("S12-29_contig1")
contig2_S12.29_plot <- plot_contig("S12-29_contig2")
contig3_S12.29_plot <- plot_contig("S12-29_contig3")
contig4_S12.29_plot <- plot_contig("S12-29_contig4")

layout2 <- "
#AAAAAAAAA############
#AAAAAAAAA#BBBBB#####F
#AAAAAAAAA#BBBBB#DDDDF
#AAAAAAAAA#BBBBB#DDDD#
#AAAAAAAAA#CCCCC#DDDD#
#AAAAAAAAA#CCCCC######
#AAAAAAAAA#CCCCC######
"
(S12.29_plot <- contig1_S12.29_plot + contig2_S12.29_plot + 
    contig3_S12.29_plot + contig4_S12.29_plot + plot_spacer() + 
  plot_layout(design=layout2))


#export all as PDFs and combine as one for final figure





