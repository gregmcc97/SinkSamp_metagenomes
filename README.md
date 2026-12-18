# SinkSamp_metagenomes
SinkSamp metagenomes data and analysis

Associated with the article ***Hospital sink drains harbour species-rich microbial communities and are enriched in resistance elements***
Pre-print: [doi: 10.64898/2026.12.16.774252](https://doi.org/10.64898/2026.12.16.774252)

Gregory E. McCallum, Matthew Kelbrick, Buthaina Al Farsi, Samuel R. Wheatley, Charlie McDonald, Mohammad R. Khan, Ginny Moore, Danielle Mclaughlan, Jonathan Folb, James P. J. Hall 

## Bash and R code for running analyses

### Sink drain metagenomics:
1. Assembly and analysis: [1_1_sink_metagenomes.bash](code/1_1_sink_metagenomes.bash)
2. Data visualisation: [1_2_sink_metagenomes_tax_profiles_AMR_heatmaps.R](code/1_2_sink_metagenomes_tax_profiles_AMR_heatmaps.R)

### Whole-genome sequencing:
3. Assembly and analysis: [2_1_WGS_analysis.bash](code/2_1_WGS_analysis.bash)
4. Assembly plots visualisation: [2_2_WGS_plots.R](code/2_2_WGS_plots.R)
5. Average nucleotide identity heatmap generation: [2_3_WGS_ani_heatmaps.R](code/2_3_WGS_ani_heatmaps.R)

### Microbiomes comparison
6. Data curation and analyses: [3_1_microbiomes_comparisons.bash](code/3_1_microbiomes_comparisons.bash)
7. Diversity analyses, statistics, and visualisation: [3_2_metagenomes_comparisons.R](code/3_2_metagenomes_comparisons.R)
8. Assessing impact of sequencing depth with rarefaction curves: [3_3_microbiomes_comparisons_rarefaction_tests.R](code/3_3_microbiomes_comparisons_rarefaction_tests.R)

## Files 
- 3D-printed SinkSampGuide to assist with sampling back draining sinks: [SinkSampGuide.stl](SinkSampGuide.stl)

Files that are named in bash and R code are found in [data](data/) for use in re-analyses.
### Sink drain metagenomes
- Tables used in R code for sink drain metagenomics: [1_sink_metagenomes/](data/1_sink_metagenomes/)

### Whole-genome sequencing
- Average nucleotide identity heatmap tables: [2_WGS_analysis/](data/2_WGS_analysis/)
- Contig plot files for three genomes: [2_WGS_analysis/contig_plots/](data/2_WGS_analysis/contig_plots/)

### Microbiomes comparison
- Files used for comparative analysis and rarefaction tests: [3_microbiomes_comparisons/](data/3_microbiomes_comparisons/)
*note that all_depths_bracken_species_merged-t10.tsv is not present due to large file size. This would need to be regenerated following the code in [3_1_microbiomes_comparisons.bash](code/3_1_microbiomes_comparisons.bash)*
- ARG abundance files for ARG diversity analysis: [3_microbiomes_comparisons/ARGs/](data/3_microbiomes_comparisons/ARGs/)

##

Questions, comments, suggestions: please [get in touch](G.E.McCallum@liverpool.ac.uk)

