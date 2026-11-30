# SinkSamp_metagenomes
SinkSamp metagenomes paper data and analysis

## Bash and R code for running analyses

### Sink drain metagenomics:
[1. Assembly and analysis:](code/1_1_sink_metagenomes.bash)
2. Data visualisation: (code/1_2_sink_metagenomes_tax_profiles_AMR_heatmaps.R)

### Whole-genome sequencing:
3. Assembly and analysis: (code/2_1_WGS_analysis.bash)
4. Assembly plots visualisation: (code/2_2_WGS_plots.R)
5. Average nucleotide identity heatmap generation: (code/2_3_WGS_ani_heatmaps.R)

### Microbiomes comparison
6. Data curation and analyses: (code/3_1_microbiomes_comparisons.bash)
7. Diversity analyses, statistics, and visualisation: (code/3_2_metagenomes_comparisons.R)
8. Assessing impact of sequencing depth with rarefaction curves: (code/3_3_microbiomes_comparisons_rarefaction_tests.R)

## Files 
- 3D-printed SinkSampGuide to assist with sampling back draining sinks:

Files that are named in bash and R code are found in (data/) for use in re-analyses.
### Sink drain metagenomes
- Tables used in R code for sink drain metagenomics: (data/1_sink_metagenomes/)

### Whole-genome sequencing
- Average nucleotide identity heatmap tables: (data/2_WGS_analysis/)
- Contig plot files for three genomes: (data/2_WGS_analysis/contig_plots/)

### Microbiomes comparison
- Files used for comparative analysis and rarefaction tests: (data/3_microbiomes_comparisons/)
*note that all_depths_bracken_species_merged-t10.tsv is not present due to large file size. This would need to be regenerated following the code in (code/3_1_microbiomes_comparisons.bash)*
- ARG abundance files for ARG diversity analysis: (data/3_microbiomes_comparisons/ARGs/)

