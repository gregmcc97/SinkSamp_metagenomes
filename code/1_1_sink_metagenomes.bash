#########################################################################################################
#
# ███    ███ ███████ ████████  █████   ██████  ███████ ███    ██  ██████  ███    ███ ██  ██████ ███████     
# ████  ████ ██         ██    ██   ██ ██       ██      ████   ██ ██    ██ ████  ████ ██ ██      ██          
# ██ ████ ██ █████      ██    ███████ ██   ███ █████   ██ ██  ██ ██    ██ ██ ████ ██ ██ ██      ███████     
# ██  ██  ██ ██         ██    ██   ██ ██    ██ ██      ██  ██ ██ ██    ██ ██  ██  ██ ██ ██           ██     
# ██      ██ ███████    ██    ██   ██  ██████  ███████ ██   ████  ██████  ██      ██ ██  ██████ ███████     
#
#
#  █████  ███    ██  █████  ██      ██    ██ ███████ ██ ███████                                             
# ██   ██ ████   ██ ██   ██ ██       ██  ██  ██      ██ ██                                                  
# ███████ ██ ██  ██ ███████ ██        ████   ███████ ██ ███████                                             
# ██   ██ ██  ██ ██ ██   ██ ██         ██         ██ ██      ██                                             
# ██   ██ ██   ████ ██   ██ ███████    ██    ███████ ██ ███████                                             
#
#########################################################################################################

# Trim raw FASTQ files (paired-end files named *_raw_1.fastq and *_raw_2.fastq for read1 and read2, respectively)
# Trim adapter sequences, quality filter (>20), and discard reads shorter than 60 bp.
for i in *raw_1.fastq; do
    cutadapt -j 4 --nextseq-trim=20 -b file:adapter.fasta -B file:adapter.fasta -m 60 \
        -o ${i/_raw_1/_trimmed_1} \
        -p ${i/_raw_1/_trimmed_2} \
        $i ${i/_1.fastq/_2.fastq}
done

# adapter.fasta contains:
>5adapter
AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT
>3adapter
GATCGGAAGAGCACACGTCTGAACTCCAGTCACGGATGACTATCTCGTATGCCGTCTTCTGCTTG


# REMOVE HUMAN READS

# Download human genome from NCBI (GRCh38.p14):
# https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/

# Create Bowtie2 index
bowtie2-build --threads 128 -f GRCh38.p14.fasta h38p14_bt2index

# Align reads
for i in *_trimmed_1.fastq; do
    bowtie2 -x ~/db/bowtie2_db/h38p14_bt2index \
        -1 $i \
        -2 ${i/_1.fastq/_2.fastq} \
        --very-sensitive -p 128 |
        samtools view -bS -@ 128 -o ${i/_1.fastq/_human_mapped.bam}
done

# Check how many reads mapped
for i in *_human_mapped.bam; do
    samtools flagstat -@ 128 $i > ${i/.bam/_flagstat.txt}
done

# Filter unmapped reads, sort, and output as FASTQ files
for i in *_human_mapped.bam; do
    samtools view -@ 128 -b -f 12 -F 256 $i |
        samtools sort -@ 128 -n |
        samtools fastq -@ 128 \
            -1 ${i/_human_mapped.bam/_nohuman_R1.fastq} \
            -2 ${i/_human_mapped.bam/_nohuman_R2.fastq}
done

# Combined alignment, flagstat and filtering command to run all steps at once:
for i in *_trimmed_1.fastq; do
    bowtie2 -x ~/db/bowtie2_db/h38p14_bt2index \
        -1 $i \
        -2 ${i/_1.fastq/_2.fastq} \
        --very-sensitive -p 128 |
        samtools view -bS -@ 128 -o ${i/_1.fastq/_human_mapped.bam} &&
    samtools flagstat -@ 128 ${i/_1.fastq/_human_mapped.bam} \
        > ${i/_1.fastq/_human_mapped_flagstat.txt} &&
    samtools view -@ 128 -b -f 12 -F 256 ${i/_1.fastq/_human_mapped.bam} |
        samtools sort -@ 128 -n |
        samtools fastq -@ 128 \
            -1 ${i/_1.fastq/_nohuman-R1.fastq} \
            -2 ${i/_1.fastq/_nohuman-R2.fastq}
done


# REMOVE DUPLICATES

for i in *-R1.fastq; do
    prinseq-lite.pl -fastq $i -fastq2 ${i/-R1/-R2} -derep 14
done

# Rename output files
for i in *prinseq_good*; do
    mv $i ${i%good_*}good.fastq
done

for i in *_R1_prinseq_good.fastq; do
    mv $i ${i/_R1_prinseq_good.fastq/_deduped-R1.fastq}
done

for i in *_R2_prinseq_good.fastq; do
    mv $i ${i/_R2_prinseq_good.fastq/_deduped-R2.fastq}
done

# Compress fastq files

for i in *.fastq; do
	pigz $i 
done




# ASSEMBLY WITH METASPADES

for i in *_deduped-R1.fastq.gz; do
    spades.py --meta -t 128 -m 400 \
        -1 $i \
        -2 ${i/R1/R2} \
        -o ${i/_trimmed_nohuman_deduped-R1.fastq.gz/_metaspades}
done

# Cannot assemble full S22 sample due to RAM limitations.
# Subsample S22 to 60% (use the same seed (-s100) to maintain read pairing)
seqtk sample -s100 s22_trimmed_nohuman_deduped-R1.fastq 0.6 \
    > s22_trimmed_nohuman_deduped-sub60-R1.fastq

seqtk sample -s100 s22_trimmed_nohuman_deduped-R2.fastq 0.6 \
    > s22_trimmed_nohuman_deduped-sub60-R2.fastq

# Reassemble
spades.py --meta -t 64 -m 350 \
    -1 s22_trimmed_nohuman_deduped-sub60-R1.fastq \
    -2 s22_trimmed_nohuman_deduped-sub60-R2.fastq \
    -o s22_metaspades-sub60


# Filter contigs and format FASTA files

# Remove contigs <1000 bp and convert output to single-line FASTA
for i in *metaspades*fasta; do
    seqkit seq -m 1000 ${i} > ${i/.fasta/-1000-ml.fasta} &&
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' \
        < ${i/.fasta/-1000-ml.fasta} \
        > ${i/.fasta/-1000.fasta} &&
    sed -i '1d' ${i/.fasta/-1000.fasta} &&
    rm ${i/.fasta/-1000-ml.fasta}
done



# KRAKEN2 TAXONOMIC PROFILING

# RAREFY READS

# Shallowest dataset is S03 (35,351,141 reads in each read file)
# Subsample all datasets to this depth using the same seed for read pairing
for i in *nohuman-R*.fastq; do
    seqtk sample -s100 $i 35351141 > rarefied/${i/.fastq/_rarefied.fastq}
done

# Run Kraken2 using the prebuilt Standard database (v20260226):
# https://benlangmead.github.io/aws-indexes/k2

for i in *R1_rarefied.fastq; do
    kraken2 --db ~/db/kraken2/standard-kraken-20260226 \
        --threads 100 \
        --use-names \
        --paired $i ${i/R1/R2} \
        --report ../kraken2_out_rarefied/${i/_trimmed_nohuman-R1_rarefied.fastq/}-rarefied-kraken2_report.txt \
        --output ../kraken2_out_rarefied/${i/_trimmed_nohuman-R1_rarefied.fastq/}-rarefied-kraken2_output.txt
done

# Run Bracken using the prebuilt database
# Read length = 150 bp; threshold = 350 (~0.001% of reads)
# 35,351,141 * 0.00001 = 353.3

# Species level
for i in *kraken2_report.txt; do
    bracken -d ~/db/kraken2/standard-kraken-20260226 \
        -i ${i} \
        -o ${i/.txt/.bracken} \
        -r 150 -t 350
done

# Genus level
for i in *kraken2_report.txt; do
    bracken -d ~/db/kraken2/standard-kraken-20260226 \
        -i ${i} \
        -o ${i/.txt/.bracken-genus} \
        -r 150 -t 350 -l 'G'
done

# Combine Bracken outputs:
# https://github.com/jenniferlu717/Bracken/blob/master/analysis_scripts/combine_bracken_outputs.py

bracken_combine_outputs.py --files *.bracken -o bracken_species_merged.tsv
bracken_combine_outputs.py --files *.bracken-genus -o bracken_genus_merged.tsv

sed -i 's/-rarefied-kraken2_report.bracken//g' bracken_species_merged.tsv
sed -i 's/-rarefied-kraken2_report.bracken-genus//g' bracken_genus_merged.tsv

# Extract classified and unclassified read counts for all samples
echo -e "sample"'\t'"total"'\t'"unclassified"'\t'"classified"'\t'"unclassified_frac"'\t'"classified_frac" \
    > kraken_report_stats.tsv &&
for i in *kraken2_report.txt; do
    classified=$(awk '$4=="R" {print $2}' $i) &&
    unclassified=$(awk '$4=="U" {print $2}' $i) &&
    total=$((classified + unclassified)) &&
    fraction_classified=$(awk -v c=$classified -v t=$total 'BEGIN {printf "%.6f", c/t}') &&
    fraction_unclassified=$(awk -v u=$unclassified -v t=$total 'BEGIN {printf "%.6f", u/t}') &&
    echo -e ${i/-rarefied-kraken2_report.txt/}'\t'${total}'\t'${unclassified}'\t'${classified}'\t'${fraction_unclassified}'\t'${fraction_classified} \
        >> kraken_report_stats.tsv
done

# Generate taxonomic profile figure with sink_metagenomes_tax_profiles_AMR_heatmaps.R script in R 



# AMRFINDERPLUS ON ASSEMBLIES

for i in *.fasta; do
    amrfinder --threads 32 -n $i --plus > amrfinder_out/${i/.fasta/_amrfinder_plus}
done

for i in *_amrfinder_plus; do
    cut -f6,9,10,11,12 $i > ${i}_cut
done


# GENERATE GENE LIST

# Generate a list of genes found in samples, with grouped names:
# element--subtype--class-gene
# e.g. STRESS--BIOCIDE--EFFLUX--srpA

for i in *plus_cut; do
    grep -v -i "Subtype" $i
done |
sort |
uniq |
while IFS=$'\t' read gene element subtype class subclass; do
    gene_rem=$(echo ${gene//[\(\)]/} |
        sed s/"'"/""/g |
        sed s/"\."/""/g |
        sed 's!/!!g') &&
    echo -e ${gene}'\t'${gene_rem}'\t'$(echo ${element}--${subtype}--${class}--${gene_rem} |
        sed 's/ /_/g' |
        sed 's!/!-!g')
done |
sort -k1,1 -u -t $'\t' |
sort -t $'\t' -k3 > gene_list.tsv


# GENERATE GENE PRESENCE/ABSENCE MATRIX WITH DIFFERENT CATEGORY VALUES

mkdir heatmap

for i in *plus_cut; do
    grep -v -i "Subtype" $i |
    while IFS=$'\t' read gene element subtype class subclass; do
        gene_rem=$(echo ${gene//[\(\)]/} |
            sed s/"'"/""/g |
            sed s/"\."/""/g |
            sed 's!/!!g') &&
        echo $gene_rem
    done > heatmap/${i/_metaspades-1000_amrfinder_plus_cut/_genes}
done

cd heatmap

# GENERATE HEATMAP WITH DIFFERENT CATEGORY VALUES

cut -f3 ../gene_list.tsv |
    sed 's/--/\t/g' |
    cut -f1,2,3 |
    sed 's/\t/--/g' |
    sort |
    uniq |
    sed 's/--/\t/g' |
    cut -f2,3 |
    sed 's/\t/--/g' > gene_list_uniq

# Manually remove any duplicates

# Generate the command below using:
a=1 &&
cat gene_list_uniq |
while read i; do
    echo "if [[ "'"${gene}"'" == "'"${name_rem}"'" ]] && [[ "'"${name_full}"'" == *"'"'$i'"'"* ]] ; then echo -e "'${name_full}'"'"'\t'"'"'"'$a'"'" ; else " &&
    a=$(echo "$a+1" | bc)
done |
tr -d '\n'


# Assign numerical values to gene categories
for i in s*_genes; do
    cat ../gene_list.tsv |
    while IFS=$'\t' read name name_rem name_full; do
        cat $i |
        while read gene; do
            if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--AMINOGLYCOSIDE"* ]]; then
                echo -e ${name_full}'\t'"1"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--BETA-LACTAM"* ]]; then
                echo -e ${name_full}'\t'"2"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--BLEOMYCIN"* ]]; then
                echo -e ${name_full}'\t'"3"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--COLISTIN"* ]]; then
                echo -e ${name_full}'\t'"4"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--EFFLUX"* ]]; then
                echo -e ${name_full}'\t'"5"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--FLUOROQUINOLONE"* ]]; then
                echo -e ${name_full}'\t'"6"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--FOSFOMYCIN"* ]]; then
                echo -e ${name_full}'\t'"7"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--GLYCOPEPTIDE"* ]]; then
                echo -e ${name_full}'\t'"8"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--IONOPHORE"* ]]; then
                echo -e ${name_full}'\t'"9"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--LINCOSAMIDE"* ]]; then
                echo -e ${name_full}'\t'"10"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--MACROLIDE"* ]]; then
                echo -e ${name_full}'\t'"11"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--PHENICOL"* ]]; then
                echo -e ${name_full}'\t'"12"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--QUINOLONE"* ]]; then
                echo -e ${name_full}'\t'"13"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--RIFAMYCIN"* ]]; then
                echo -e ${name_full}'\t'"14"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--SULFONAMIDE"* ]]; then
                echo -e ${name_full}'\t'"15"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--TETRACYCLINE"* ]]; then
                echo -e ${name_full}'\t'"16"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"AMR--TRIMETHOPRIM"* ]]; then
                echo -e ${name_full}'\t'"17"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"ACID--NA"* ]]; then
                echo -e ${name_full}'\t'"18"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"BIOCIDE--EFFLUX"* ]]; then
                echo -e ${name_full}'\t'"19"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"BIOCIDE--QUATERNARY_AMMONIUM"* ]]; then
                echo -e ${name_full}'\t'"20"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"HEAT--NA"* ]]; then
                echo -e ${name_full}'\t'"21"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--ARSENIC"* ]]; then
                echo -e ${name_full}'\t'"22"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--CADMIUM"* ]]; then
                echo -e ${name_full}'\t'"23"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--CHROMATE"* ]]; then
                echo -e ${name_full}'\t'"24"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--COPPER"* ]]; then
                echo -e ${name_full}'\t'"25"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--MERCURY"* ]]; then
                echo -e ${name_full}'\t'"26"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--NA"* ]]; then
                echo -e ${name_full}'\t'"27"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--NICKEL"* ]]; then
                echo -e ${name_full}'\t'"28"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--SILVER"* ]]; then
                echo -e ${name_full}'\t'"29"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"METAL--TELLURIUM"* ]]; then
                echo -e ${name_full}'\t'"30"
            else if [[ "${gene}" == "${name_rem}" ]] && [[ "${name_full}" == *"VIRULENCE--NA"* ]]; then
                echo -e ${name_full}'\t'"31"
            else
                echo -e ${name_full}'\t'"0"
            fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi ; done |
        sort -r |
        uniq |
        grep -m1 "\<${name_full}\>"
    done > column_${i}
done

# Generate heatmap column files
for i in s*genes; do
    (echo ${i/_genes/} && cut -f2 column_${i}) > heatmap_${i/_genes/}
done

# Generate first column for heatmap
(echo -en '\n' && cut -f3 ../gene_list.tsv) > heatmap_list

# Generate heatmap command
(echo paste heatmap_list &&
    for i in heatmap_s*; do
        echo $i
    done &&
    echo "| sed 's/\t/,/g' > heatmap_table_amrfinderplus.csv") |
    sed ':a;N;$!ba;s/\n/ /g' > command.txt

parallel -j1 < command.txt

# Transpose table
for j in heatmap_table_amrfinderplus.csv; do
    c=1 &&
    file=${j} &&
    num_lines=$(echo "$(head -1 $file | tr -cd , | wc -c) + 1" | bc) &&
    for ((i=0; i<num_lines; i++)); {
        cut -d, -f$c "$file" | paste -sd ',' ;
        ((c++));
    } > ${j/.csv/_trans.csv}
done


# Use for AMR heatmap in sink_metagenomes_tax_profiles_AMR_heatmaps.R script in R 



# FIND PLASMID CONTIGS

# Run geNomad on metagenomes with score calibration:
# https://portal.nersc.gov/genomad/score_calibration.html

for i in *fasta; do
    genomad end-to-end -t 128 --enable-score-calibration \
        $i \
        genomad_output/${i/.fasta/} \
        ~/db/genomad_db-v1.9/
done

# Copy all plasmid summary files into the same directory

# Filter for plasmid scores >0.9
for i in *summary.tsv; do
    awk -F'\t' 'NR==1 || ($6+0) >= 0.9' $i > ${i/.tsv/_0.9.tsv}
done

# Use plasmid stats here calculated here (%ARGs on plasmids etc.) for figure in sink_metagenomes_tax_profiles_AMR_heatmaps.R script


# ARG ABUNDANCE IN METAGENOMES

# Run AMRFinderPlus and output FASTA files of all genes found
for i in *1000*fasta; do
    echo amrfinder --name ${i/_metaspades-1000.fasta/} --nucleotide_output amrfinder_out/meta-1000/abundance/${i/_metaspades-1000.fasta/_amrfinder_out.fasta} \ 
	--threads 8 -n $i --plus -o amrfinder_out/meta-1000/abundance/${i/_metaspades-1000.fasta/_amrfinder_plus}
done

# Convert FASTA files to single-line format
for i in *fasta; do
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' \
        < $i > ${i/.fasta/-sl.fasta} &&
    sed -i '1d' ${i/.fasta/-sl.fasta} &&
    rm $i &&
    mv ${i/.fasta/-sl.fasta} $i
done


# GENERATE AMRFINDERPLUS GENE LISTS WITH FULL DESCRIPTIONS

for i in *plus; do
    grep -v "Element symbol" $i
done |
cut -f7,10,11,12,13 |
sort |
uniq > amrfinder_list_uniq-full

# Manually remove 3 duplicates: aac(6')-I, blaOXA, copB

grep "AMR" amrfinder_list_uniq-full > amrfinder_list_uniq-AMR

grep "STRESS" amrfinder_list_uniq-full |
    grep "BIOCIDE" > amrfinder_list_uniq-biocide

grep "STRESS" amrfinder_list_uniq-full |
    grep "METAL" > amrfinder_list_uniq-metal

grep "STRESS" amrfinder_list_uniq-full |
    grep -v "BIOCIDE" |
    grep -v "METAL" > amrfinder_list_uniq-otherstress

grep -v "AMR" amrfinder_list_uniq-full |
    grep -v "STRESS" > amrfinder_list_uniq-other


# COVERM: GENE RELATIVE ABUNDANCE

# Run CoverM using rarefied FASTQ files (subsampled to the same number of reads)
for i in ~/sink_samp/metagenomics/new_reads/rarefied/*-R1_rarefied.fastq; do
    coverm contig -c ${i} ${i/R1/R2} \
        --reference ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/abundance/all_amrplusgenes.fasta \
        -t 32 \
        --min-covered-fraction 0 \
        -m mean covered_bases length count reads_per_base rpkm \
        --min-read-percent-identity 85 \
        --min-read-aligned-percent 75 \
        -o ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/abundance/output_coverm-amrfinder/$(basename ${i/_trimmed_nohuman-R1_rarefied.fastq/})_amrfinder-coverm
done

# As reads are already rarefied, no further normalisation for read number is needed.
# Normalise for gene length using reads_per_base.
# Set abundance to 0 if covered_fraction <0.5 or fewer than 3 reads mapped to the gene.

for i in *coverm; do
    echo -e gene'\t'covered_bases'\t'length'\t'covered_fraction'\t'count'\t'reads_per_base'\t'total_reads_per_base'\t'true_abundance \
        > ${i}-abundance &&
    total_reads_per_base=$(tail -n+2 $i | cut -f6 | paste -sd+ | bc) &&
    tail -n+2 $i |
    while IFS=$'\t' read gene mean covered_bases length count reads_per_base rpkm; do
        covered_fraction=$(echo "scale=5; ${covered_bases} / ${length}" |
            bc -l |
            awk '{printf "%.5f", $0}' |
            sed 's/0*$//;s/\.$//') &&
        if (( $(echo "${count} < 3" | bc -l) )) ||
            (( $(echo "${covered_fraction} < 0.5" | bc -l) )); then
            true_abundance=0
        else
            true_abundance=${reads_per_base}
        fi &&
        echo -e ${gene}'\t'${covered_bases}'\t'${length}'\t'${covered_fraction}'\t'${count}'\t'${reads_per_base}'\t'${total_reads_per_base}'\t'${true_abundance}
    done >> ${i}-abundance
done

# Add full gene names to allow separation by ARG family
for i in *-coverm-abundance; do
    echo -e "gene_name"'\t'"gene_rm"'\t'"full_name"'\t'"$(head -1 $i)" > ${i}-full &&
    tail -n+2 $i |
    while read line; do
        gene=$(echo "$line" | cut -f1) &&
        full_gene=$(grep -m1 "${gene}" ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/gene_list.tsv) &&
        echo -e "${full_gene}"'\t'"${line}" >> ${i}-full
    done
done

# Extract ARGs only
for i in *coverm-abundance-full; do
    cut -f1 ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/abundance/amrfinder_list_uniq-AMR |
    while read gene; do
        awk -F'\t' '$1 == "'${gene}'"' $i
    done > ${i}-AMR
done

# Extract biocide genes only
for i in *coverm-abundance-full; do
    cut -f1 ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/abundance/amrfinder_list_uniq-biocide |
    while read gene; do
        awk -F'\t' '$1 == "'${gene}'"' $i
    done > ${i}-biocide
done

# Extract metal resistance genes only
for i in *coverm-abundance-full; do
    cut -f1 ~/sink_samp/metagenomics/new_reads/assemblies/amrfinder_out/meta-1000/abundance/amrfinder_list_uniq-metal |
    while read gene; do
        awk -F'\t' '$1 == "'${gene}'"' $i
    done > ${i}-metal
done


# GENERATE ABUNDANCE MATRICES
mkdir columns-all

echo "" > columns-all/genes-list &&
tail -n+2 s02_amrfinder-coverm-abundance-full |
    cut -f3 >> columns-all/genes-list

for i in *-full; do
    echo ${i/_amrfinder-coverm-abundance-full/} \
        > columns-all/${i/_amrfinder-coverm-abundance-full/_column} &&
    cut -f11 $i |
        tail -n+2 >> columns-all/${i/_amrfinder-coverm-abundance-full/_column}
done

cd columns-all

paste genes-list *_column |
    sed 's/\t/,/g' > abundances_all.csv

cp *csv ..
