############################################################################################
#
# ███    ███ ██  ██████ ██████   ██████  ██████  ██  ██████  ███    ███ ███████ ███████     
# ████  ████ ██ ██      ██   ██ ██    ██ ██   ██ ██ ██    ██ ████  ████ ██      ██          
# ██ ████ ██ ██ ██      ██████  ██    ██ ██████  ██ ██    ██ ██ ████ ██ █████   ███████     
# ██  ██  ██ ██ ██      ██   ██ ██    ██ ██   ██ ██ ██    ██ ██  ██  ██ ██           ██     
# ██      ██ ██  ██████ ██   ██  ██████  ██████  ██  ██████  ██      ██ ███████ ███████     
#
#
#  ██████  ██████  ███    ███ ██████   █████  ██████  ██ ███████  ██████  ███    ██ ███████ 
# ██      ██    ██ ████  ████ ██   ██ ██   ██ ██   ██ ██ ██      ██    ██ ████   ██ ██      
# ██      ██    ██ ██ ████ ██ ██████  ███████ ██████  ██ ███████ ██    ██ ██ ██  ██ ███████ 
# ██      ██    ██ ██  ██  ██ ██      ██   ██ ██   ██ ██      ██ ██    ██ ██  ██ ██      ██ 
#  ██████  ██████  ██      ██ ██      ██   ██ ██   ██ ██ ███████  ██████  ██   ████ ███████ 
#
############################################################################################


# Comparison to other microbiomes
# First, gather list of SRRs of samples I want to download, make file called downloaded-samples.tsv with sample names and accessions
# Then use sra-tools fastq-dump to download the fastqs

# Extract just SRR accessions from downloaded-samples.tsv
cut -f4 downloaded-samples.tsv | tail -n+2 > srr-list.txt

while read accession ; do
    fastq-dump --split-3 -O downloaded_reads $accession
done < srr-list.txt

# Rename reads
for i in *_*fastq ; do
    grep "\<${i%%_*}\>" downloaded-samples.tsv |
    while read site abbr sample srr ; do
        cp $i renamed/${sample}_raw_${i##*_}
    done
done


# Process reads:

# FastQC
for i in *raw_1.fastq ; do
    echo fastqc -t2 -o fastqc/ $i
done

multiqc .

# Trim raw fastqs

# CHECK WHAT ILLUMINA MACHINE USED with entrez:
# For all:
echo -e "$(head -1 downloaded-samples.tsv)"'\t'"Illumina machine" > downloaded-samples-illumina.tsv &&
while read line ; do
    sra=$(echo "${line}" | cut -f4) &&
    echo -e "${line}"'\t'$(esearch -db sra -query ${sra} </dev/null | efetch -format runinfo | cut -d',' -f20 | tail -1) >> downloaded-samples-illumina.tsv
done < <(tail -n+2 downloaded-samples.tsv)

# Quality trim and remove adapters

# CHANGE TO -q 20 if not two-colour-chemistry - see illumina list.
# If using Illumina NovaSeq 6000 --> --nextseq-trim.
# If using HiSeq or Genome Analyzer II --> -q 20:
for i in *raw_1.fastq ; do
    if [[ $(grep "\<${i/_raw_1.fastq/}\>" ../../downloaded-samples-illumina.tsv | cut -f5) == "Illumina NovaSeq 6000" ]] ; then
        echo "cutadapt -j 8 --nextseq-trim=20 -b file:adapter-new.fasta -B file:adapter-new.fasta -a file:adapter-new.fasta -A file:adapter-new.fasta -m 60 -O 5 -o ${i/_raw_1/_trimmed_1} -p ${i/_raw_1/_trimmed_2} $i ${i/_1.fastq/_2.fastq}"
    else
        echo "cutadapt -j 8 -q 20 -b file:adapter-new.fasta -B file:adapter-new.fasta -a file:adapter-new.fasta -A file:adapter-new.fasta -m 60 -O 5 -o ${i/_raw_1/_trimmed_1} -p ${i/_raw_1/_trimmed_2} $i ${i/_1.fastq/_2.fastq}"
    fi
done > cutadaptcomm

parallel -j 16 < cutadaptcomm


# adapter-new.fasta contains:
>5adapter
AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT
>3adapter
GATCGGAAGAGCACACGTCTGAACTCCAGTCACGGATGACTATCTCGTATGCCGTCTTCTGCTTG
>nextera_transposase_1
TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG
>nextera_transposase_2
GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG
>nextera_core_1
CTGTCTCTTATACACATCT
>nextera_core_2
AGATGTGTATAAGAGACAG


# Remove human reads:

# Align reads:
for i in *_trimmed_1.fastq ; do
    bowtie2 -x ~/db/bowtie2_db/h38p14_bt2index \
        -1 $i \
        -2 ${i/_1.fastq/_2.fastq} \
        --very-sensitive \
        -p 128 |
    samtools view -bS -@ 128 -o ${i/_1.fastq/_human_mapped.bam}
done

# Check how many mapped:
for i in *_human_mapped.bam ; do
    samtools flagstat -@ 128 $i > ${i/.bam/_flagstat.txt}
done

# Filter for unmapped, sort, then output as fastqs
for i in *_human_mapped.bam ; do
    samtools view -@ 128 -b -f 12 -F 256 $i |
    samtools sort -@ 128 -n |
    samtools fastq -@ 128 \
        -1 ${i/_human_mapped.bam/_nohuman_R1.fastq} \
        -2 ${i/_human_mapped.bam/_nohuman_R2.fastq}
done


# One command:
for i in *_trimmed_1.fastq ; do
    bowtie2 -x ~/db/bowtie2_db/h38p14_bt2index \
        -1 $i \
        -2 ${i/_1.fastq/_2.fastq} \
        --very-sensitive \
        -p 128 |
    samtools view -bS -@ 128 -o ${i/_1.fastq/_human_mapped.bam} &&
    samtools flagstat -@ 128 ${i/_1.fastq/_human_mapped.bam} > ${i/_1.fastq/_human_mapped_flagstat.txt} &&
    samtools view -@ 128 -b -f 12 -F 256 ${i/_1.fastq/_human_mapped.bam} |
    samtools sort -@ 128 -n |
    samtools fastq -@ 128 \
        -1 ${i/_1.fastq/_nohuman-R1.fastq} \
        -2 ${i/_1.fastq/_nohuman-R2.fastq}
done


# Count reads for each sample (run in parallel to speedup process):
for i in *_nohuman-R1.fastq ; do
    echo "echo -e ${i}'\t'"'$(( $(wc -l < '${i}') / 4 ))'" >> nohum-wc.txt"
done > wc-nohumcomm

parallel -j 50 < wc-nohumcomm


# Rarefy all reads

# Shallowist dataset is BE-03 - 5,130,020 reads in read1 and read2
# Subsample all to 5 million - use seqtk with the same seed to ensure read1 and read2 are paired:
for i in *nohuman-R*.fastq ; do
    seqtk sample -s100 $i 5000000 > rarefied/${i/_trimmed_nohuman/_rarefied}
done

# Compress all fastqs
pigz *fastq


# Run kraken2 - prebuilt database from https://benlangmead.github.io/aws-indexes/k2 standard index v20260226
for i in *rarefied-R1.fastq ; do
    kraken2 --db ~/db/kraken2/standard-kraken-20260226 \
        --threads 40 \
        --use-names \
        --paired $i ${i/R1/R2} \
        --report kraken2_out_rarefied/${i/_rarefied-R1.fastq/}-rarefied-kraken2_report.txt \
        --output kraken2_out_rarefied/${i/_rarefied-R1.fastq/}-rarefied-kraken2_output.txt
done


# Run bracken using prebuilt bracken database. bracken threshold as default (10)
# Get average lengths then decide which bracken kmer size to use:
# If >=125 --> use 150mer bracken, if <125 --> use 100mer, if <75, use 50mer
# Takes first 100k reads and gets average length:

for i in *-rarefied-kraken2_report.txt ; do
    outfile=~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/kraken2_out_rarefied/threshold10/$(basename ${i/-kraken2_report.txt/}).bracken-t10 &&
    reportfile=~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/kraken2_out_rarefied/threshold10/reports/$(basename ${i/-kraken2_report.txt/}).bracken-t10.breport &&
    avg=$(zcat ~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/${i/-rarefied-kraken2_report.txt/}_rarefied-R1.fastq.gz |
        awk 'NR%4==2 {sum+=length($0); n++; if(n==100000) exit} END {print sum/n}') &&
    if (( $(echo "$avg < 75" | bc -l) )); then
        bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 50
    else
        if (( $(echo "$avg < 125" | bc -l) )); then
            bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 100
        else
            if (( $(echo "$avg >=125" | bc -l) )); then
                bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 150
            else
                echo -e ${i}'\t'"FAIL"
            fi
        fi
    fi
done


# Also just for genus level:
for i in *-rarefied-kraken2_report.txt ; do
    outfile=~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/kraken2_out_rarefied/threshold10/$(basename ${i/-kraken2_report.txt/}).bracken-genus-t10 &&
    reportfile=~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/kraken2_out_rarefied/threshold10/reports-genus/$(basename ${i/-kraken2_report.txt/}).bracken-genus-t10.breport &&
    avg=$(zcat ~/sink_samp/metagenomics/other_datasets/all_reads/rarefied/${i/-rarefied-kraken2_report.txt/}_rarefied-R1.fastq.gz |
        awk 'NR%4==2 {sum+=length($0); n++; if(n==100000) exit} END {print sum/n}') &&
    if (( $(echo "$avg < 75" | bc -l) )); then
        bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 50 -l 'G'
    else
        if (( $(echo "$avg < 125" | bc -l) )); then
            bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 100 -l 'G'
        else
            if (( $(echo "$avg >=125" | bc -l) )); then
                bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 150 -l 'G'
            else
                echo -e ${i}'\t'"FAIL"
            fi
        fi
    fi
done



# Combine bracken outputs https://github.com/jenniferlu717/Bracken/blob/master/analysis_scripts/combine_bracken_outputs.py
bracken_combine_outputs.py --files *.bracken-t10 -o all_samples_rarefied_bracken_species_merged-t10.tsv
bracken_combine_outputs.py --files *.bracken-genus-t10 -o all_samples_rarefied_bracken_genus_merged-t10.tsv

sed -i 's/-rarefied.bracken-t10//g' all_samples_rarefied_bracken_species_merged-t10.tsv
sed -i 's/-rarefied.bracken-genus-t10//g' all_samples_rarefied_bracken_genus_merged-t10.tsv


# Get unclassified read counts for all samples:
echo -e "sample"'\t'"total"'\t'"unclassified"'\t'"classified"'\t'"unclassified_frac"'\t'"classified_frac" > kraken_report_stats.tsv &&
for i in *kraken2_report.txt ; do
    classified=$(awk '$4=="R" {print $2}' $i) &&
    unclassified=$(awk '$4=="U" {print $2}' $i) &&
    total=$((classified + unclassified)) &&
    fraction_classified=$(awk -v c=$classified -v t=$total 'BEGIN {printf "%.6f", c/t}') &&
    fraction_unclassified=$(awk -v u=$unclassified -v t=$total 'BEGIN {printf "%.6f", u/t}') &&
    echo -e ${i/-rarefied-kraken2_report.txt/}'\t'${total}'\t'${unclassified}'\t'${classified}'\t'${fraction_unclassified}'\t'${fraction_classified} >> kraken_report_stats.tsv
done


# For plotting taxonomic profiles of all the samples, in bracken-genus reports directory,
# convert bracken genus reports to mpa (d__Domain|p__Phylum etc)
# https://github.com/jenniferlu717/KrakenTools/blob/master/kreport2mpa.py:

# In reports-genus/
for i in *.bracken-genus-t10.breport ; do
    kreport2mpa.py -r $i -o ${i}-mpa
done

# Get list of all mpa level names
cut -f1 *mpa |
    sed 's/(//g' |
    sed 's/)//g' |
    sort |
    uniq > mpa_genus.txt

# Add mpa name to merged bracken genus table
cat all_samples_rarefied_bracken_genus_merged-t10.tsv |
while read line ; do
    name=$(echo "$line" | cut -f1 | sed 's/\s/_/g' | sed 's/(//g' | sed 's/)//g') &&
    echo -e $(grep "\<g__${name}\>" reports-genus/mpa_genus.txt)'\t'"${line}"
done > all_samples_rarefied_bracken_genus_merged-t10-mpa.tsv


# Run gracken to generate Newick tree from Bracken output for unifrac analysis
# https://github.com/jonasoh/gracken
gracken --input_dir reports/ --out_prefix gracken_species_ncbi_tree-rarefied-t10 --mode bracken

# Had to add these lines to end of gracken.py to fix error when importing into R later on
# due to species names having apostrophes or other illegal Newick characters:

#_____________________________________________________________________________________________
    # Make species names safe for Newick/ape.
    # ETE3 does not treat apostrophes as illegal Newick characters,
    # but ape::read.tree() does.
    def newick_safe_name(name):
        return re.sub(r"[':;(),\[\]]", "_", str(name))

    wide_otu_table["species"] = wide_otu_table["species"].map(newick_safe_name)

    for leaf in tree.get_leaves():
        leaf.name = newick_safe_name(leaf.name)

    wide_otu_table.to_csv(f"{args.out_prefix}.otu.csv", sep=",", index=False)
    tree.write(outfile=f"{args.out_prefix}.tree", format=1, quoted_node_names=False)
#_____________________________________________________________________________________________


# Also profile ARGs using RGI to get ARG abundance across the microbiomes

# First download CARD database in ~/db/rgi_db:
rgi auto_load

# Then run rgi in metagenomic mode (bwt):
for i in *_rarefied-R1.fastq.gz ; do
    mkdir rgi_out/${i/_rarefied-R1.fastq.gz/_rgi}/
done

for i in *_rarefied-R1.fastq.gz ; do
    rgi bwt -1 $i \
        -2 ${i/R1/R2} \
        -o rgi_out/${i/_rarefied-R1.fastq.gz/_rgi}/${i/_rarefied-R1.fastq.gz/_rgi} \
        --threads 128 \
        --aligner kma
done


### Use these data in microbiomes_comparisons.R for diversity analyses

# But should we be rarefying when using these different datasets? Test rarefaction curves:


#######################################
#### TESTING KRAKEN2 RAREFICATION #####
#######################################

# Can run kraken2 on full data, then rarefy the kraken2_output files multiple times.
# Allows us to try multiple rarefication depths, and also can randomly subsample many times to see variance caused.

# First, run kraken2 on full, non-rarefied samples - prebuilt database from https://benlangmead.github.io/aws-indexes/k2 standard index v20260226
for i in *_trimmed_nohuman-R1.fastq.gz ; do
    kraken2 --db ~/db/kraken2/standard-kraken-20260226 \
        --threads 40 \
        --paired $i ${i/R1/R2} \
        --report kraken2_out/${i/_trimmed_nohuman-R1.fastq.gz/}-kraken2_report.txt \
        --output kraken2_out/${i/_trimmed_nohuman-R1.fastq.gz/}-kraken2_output.txt
done


# Shuf command to randomly shuffle the kraken2 output files before subsampling
for i in *output.txt ; do
    shuf $i > shuffled/${i/.txt/-shuf.txt}
done


# Need to be able to convert kraken2_output files into kraken2_reports, as Bracken requires kraken2_report files
# Can do this using KrakenTools make_kreport.py tool.
# To do this, first need to generate a kraken2 taxonomy using KrakenTools make_ktaxonomy.py:

make_ktaxonomy.py \
    --nodes ~/db/kraken2/standard-kraken-20260226/nodes.dmp \
    --names ~/db/kraken2/standard-kraken-20260226/names.dmp \
    --seqid2taxid ~/db/kraken2/standard-kraken-20260226/seqid2taxid.map \
    -o ~/db/kraken2/standard-kraken-20260226/db_taxonomy.txt

# Make reports for full, non-subsampled outputs
# For make_kreport.py to work, the 3rd column needs to be taxid, not a human-readable name.
# So be sure not to use --use-names when running kraken2 if using make_kreport.py

for i in *-kraken2_output-shuf.txt ; do
    sample=${i/-kraken2_output-shuf.txt/} &&
    grep "${sample}" files_list.txt |
    while IFS=$'\t' read samp length max line maxlinemil ; do
        make_kreport.py -i $i \
            -t ~/db/kraken2/standard-kraken-20260226/db_taxonomy.txt \
            -o raw_reports/${sample}--${maxlinemil}_report.txt
    done
done


# Then get subsamples by using head to get different amount of lines
# (using file with total line count for each sample, and the maximum subsample to do)

cut -f1 files_list.txt |
while read line ; do
    mkdir subsamples/${line} &&
    mkdir subsamples/${line}/reports
done

for i in *-kraken2_output-shuf.txt ; do
    sample=${i/-kraken2_output-shuf.txt/} &&
    grep "${sample}" files_list.txt |
    while IFS=$'\t' read samp length max line maxlinemil ; do
        head -${line} subsample_list.txt |
        while IFS=$'\t' read subsampline linemil threshold ; do
            echo "head -${subsampline} $i > subsamples/${sample}/${sample}--${linemil}_output.txt && make_kreport.py -i subsamples/${sample}/${sample}--${linemil}_output.txt -t ~/db/kraken2/standard-kraken-20260226/db_taxonomy.txt -o subsamples/${sample}/reports/${sample}--${linemil}_report.txt && pigz subsamples/${sample}/${sample}--${linemil}_output.txt"
        done
    done
done > subsamplecomm.txt

# Rub subsample commands in parallel
parallel -j 50 < subsamplecomm.txt


# Run bracken - can adjust this to use different thresholds, but here we use default threshold of 10.
# And output all bracken reports into one directory

# Get average lengths then decide which bracken kmer size to use:
# If >=125 --> use 150mer bracken, if <125 --> use 100mer, if <75, use 50mer
# Takes first 100k reads and gets average length:

for i in subsamples/*/reports/*_report.txt ; do
    outfile=~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/subsamples/bracken_reports_t10_withraw/$(basename ${i/.txt/}).bracken-t10 &&
    avg=$(zcat ~/sink_samp/metagenomics/other_datasets/all_reads/$(basename ${i%%--*})_trimmed_nohuman-R1.fastq.gz |
        awk 'NR%4==2 {sum+=length($0); n++; if(n==100000) exit} END {print sum/n}') &&
    if (( $(echo "$avg < 75" | bc -l) )); then
        bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 50
    else
        if (( $(echo "$avg < 125" | bc -l) )); then
            bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 100
        else
            if (( $(echo "$avg >=125" | bc -l) )); then
                bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 150
            else
                echo -e ${i}'\t'"FAIL"
            fi
        fi
    fi
done


# And for raw (non-subsampled) kraken reports:
for i in *_report.txt ; do
    outfile=~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/subsamples/bracken_reports_t10_withraw/$(basename ${i/.txt/}).bracken-t10 &&
    avg=$(zcat ~/sink_samp/metagenomics/other_datasets/all_reads/${i%%--*}_trimmed_nohuman-R1.fastq.gz |
        awk 'NR%4==2 {sum+=length($0); n++; if(n==100000) exit} END {print sum/n}') &&
    if (( $(echo "$avg < 75" | bc -l) )); then
        bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 50
    else
        if (( $(echo "$avg < 125" | bc -l) )); then
            bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 100
        else
            if (( $(echo "$avg >=125" | bc -l) )); then
                bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -r 150
            else
                echo -e ${i}'\t'"FAIL"
            fi
        fi
    fi
done


# Add the failed brackens (just some 000.00001 files that were 100% unclassified,
# just add first line of bracken report so it appeas as empty):

head -1 WW-05/reports/WW-05--000.0001_report.bracken > bracken_head

for i in */reports/*report.txt ; do
    echo $(basename ${i/_report.txt/})
done > reports.txt

for i in bracken_reports_t10_withraw/*bracken-t10 ; do
    echo $(basename ${i/_report.bracken-t10/})
done > reports-t10.txt

grep -vf reports-t10.txt reports.txt > reports-not.txt

cat reports-not.txt |
while read line ; do
    cp bracken_head bracken_reports_t10_withraw/${line}_report.bracken-t10
done


# Then combine bracken outputs https://github.com/jenniferlu717/Bracken/blob/master/analysis_scripts/combine_bracken_outputs.py
bracken_combine_outputs.py --files *.bracken-t10 -o all_depths_bracken_species_merged-t10.tsv

sed -i 's/_report.bracken-t10//g' all_depths_bracken_species_merged-t10.tsv


# Make metadata file:
echo -e "file"'\t'"Sample"'\t'"Env"'\t'"linemil"'\t'"Depth" > ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/all_depths_metadata_unsorted.txt &&
for i in *bracken ; do
    sample=${i%%--*} &&
    linemil=$(echo ${i##*--} | sed 's/_report.bracken//g') &&
    tab=$'\t' &&
    echo -e ${i/_report.bracken}'\t'${sample}'\t'$(grep "${sample}" ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/all_samples | cut -f2)'\t'${linemil}'\t'$(grep "$tab$linemil" ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/subsample_list.txt | cut -f1) >> ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/all_depths_metadata_unsorted.txt
done

# Add the raw depths:
for i in *bracken ; do
    sample=${i%%--*} &&
    linemil=$(echo ${i##*--} | sed 's/_report.bracken//g') &&
    tab=$'\t' &&
    echo -e ${i/_report.bracken}'\t'${sample}'\t'$(grep "${sample}" ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/all_samples | cut -f2)'\t'${linemil}'\t'$(grep "$sample" ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/files_list.txt | cut -f2) >> ~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/shuffled/all_depths_metadata_unsorted.txt
done

# Sort the metadata file:
head -1 all_depths_metadata_unsorted.txt > all_depths_metadata.txt &&
tail -n+2 all_depths_metadata_unsorted.txt | sort -k1 >> all_depths_metadata.txt


### Use all_depths_bracken_species_merged-t10.tsv and all_depths_metadata.txt in microbiomes_comparisons_rarefaction_tests.R to plot rarefaction curves for species richness


# Generate bracken files for non-rarefied samples.

# Using the non-shuffled, full Kraken2 reports
# Bracken threshold of 10 (default) at species level
for i in *_report.txt ; do
    outfile=~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/bracken_output_thresh10/$(basename ${i/-kraken2_report.txt/}).bracken &&
    reportfile=~/sink_samp/metagenomics/other_datasets/all_reads/kraken2_out/bracken_output_thresh10/reports/$(basename ${i/-kraken2_report.txt/}).bracken.breport &&
    avg=$(zcat ~/sink_samp/metagenomics/other_datasets/all_reads/${i/-kraken2_report.txt/}_trimmed_nohuman-R1.fastq.gz |
        awk 'NR%4==2 {sum+=length($0); n++; if(n==100000) exit} END {print sum/n}') &&
    if (( $(echo "$avg < 75" | bc -l) )); then
        bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 50
    else
        if (( $(echo "$avg < 125" | bc -l) )); then
            bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 100
        else
            if (( $(echo "$avg >=125" | bc -l) )); then
                bracken -d ~/db/kraken2/standard-kraken-20260226 -i ${i} -o $outfile -w $reportfile -r 150
            else
                echo -e ${i}'\t'"FAIL"
            fi
        fi
    fi
done


# Run gracken to generate Newick tree from Bracken output for unifrac analysis
# https://github.com/jonasoh/gracken
gracken --input_dir bracken_output_thresh10/reports/ --out_prefix bracken_output_thresh10/gracken_species_ncbi_tree-thresh10 --mode bracken

# Using amended Gracken code to fix issues when species names have apostrophes or other illegal Newick characters:


# Combine bracken outputs https://github.com/jenniferlu717/Bracken/blob/master/analysis_scripts/combine_bracken_outputs.py
bracken_combine_outputs.py --files bracken_output_thresh10/*.bracken -o bracken_output_thresh10/all_samples_bracken_species_merged_allthresh10.tsv

sed -i 's/.bracken//g' bracken_output_thresh10/all_samples_bracken_species_merged_allthresh10.tsv


### Use these data in microbiomes_comparisons.R for diversity analyses of non-rarefied data
