#################################################################
#
# ██     ██  ██████  ███████                                    
# ██     ██ ██       ██                                         
# ██  █  ██ ██   ███ ███████                                    
# ██ ███ ██ ██    ██      ██                                    
#  ███ ███   ██████  ███████                                    
#
#
#  █████  ███    ██  █████  ██      ██    ██ ███████ ██ ███████ 
# ██   ██ ████   ██ ██   ██ ██       ██  ██  ██      ██ ██      
# ███████ ██ ██  ██ ███████ ██        ████   ███████ ██ ███████ 
# ██   ██ ██  ██ ██ ██   ██ ██         ██         ██ ██      ██ 
# ██   ██ ██   ████ ██   ██ ███████    ██    ███████ ██ ███████ 
#
#################################################################


# ASSEMBLE GENOMES

# Move raw reads to new directory and rename to final genome names
for i in *fastq.gz; do
    mv $i ${i##*_}
done

for i in *fastq.gz; do
    mv $i ${i/.fastq/_raw.fastq}
done

# Filter reads:
# First remove reads shorter than 1000 bp, then retain the top 95% quality reads
for i in *_raw.fastq.gz; do
    filtlong --min_length 1000 $i \
        > ${i/_raw.fastq.gz/_filt1k.fastq} &&
    filtlong --keep_percent 95 ${i/_raw.fastq.gz/_filt1k.fastq} \
        > ${i/_raw.fastq.gz/_filt1k95.fastq}
done

# Compress fastq files
pigz *fastq


# AUTOCYCLER ASSEMBLY

# Run autocycler_full on each genome with 28 threads and 4 jobs
autocycler_full.sh ../[GENOME]_filt1k95.fastq.gz 28 4

# Generate script to run Autocycler on each isolate
(
    echo '#!/bin/bash'
    echo ""
    for i in *filt1k95.fastq.gz; do
        echo "mkdir ${i/_filt1k95.fastq.gz/_autocycler}"
        echo "cd ${i/_filt1k95.fastq.gz/_autocycler}"
        echo "echo Assembling ${i}"
        echo date
        echo "autocycler_full.sh ../${i} 32 6"
        echo "echo done"
        echo date
        echo "cd $(pwd)"
    done
) > autocyclercomm.sh &&
chmod +x autocyclercomm.sh

# Move outputs into one directory and rename using sample names
for i in *_autocycler; do
    cp ${i}/autocycler_out/consensus_assembly.fasta output/${i}.fasta
done

# Replace spaces in contig names with - to preserve information during Medaka polishing
for i in *.fasta; do
    sed -i 's/ /-/g' $i
done

# Polish assemblies with Medaka
for i in *.fasta; do
    medaka_consensus -t 128 \
        -i ../${i/_autocycler.fasta/_filt1k95.fastq.gz} \
        -d $i \
        -o ../autocycler_medaka/${i/autocycler.fasta/medaka} \
        -m r1041_e82_400bps_sup_variant_v4.2.0
done

# Move Medaka outputs into one directory and rename using sample names
for i in *_medaka; do
    cp ${i}/consensus.fasta output/${i}.fasta
done

# Adjust FASTA headers, add sample names, and reorder contigs by length
for i in *_medaka.fasta; do
    grep ">" $i |
    while read line; do
        echo "$line" |
        while IFS='-' read num len circ top rest; do
            length=$(echo ""$(grep -A1 "$line" $i | tail -1 | wc -c)" - 1" | bc) &&
            echo ">${i/_medaka.fasta/}_contig${num/>/} length=${length} ${circ}" &&
            grep -A1 "$line" $i | tail -1
        done
    done |
    seqkit sort --by-length --reverse |
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' |
    sed '/^$/d' > ${i/_medaka.fasta/_polished.fasta}
done


# REORIENT CONTIGS WITH DNAAPLER

# Only reorient complete circular contigs
for i in *_polished.fasta; do
    dnaapler all -i $i \
        -o reoriented/${i/_polished.fasta/} \
        -t 64
done

# Format reoriented FASTA files as single-line sequences
for i in *_polished.fasta; do
    cat reoriented/${i/_polished.fasta/}/dnaapler_reoriented.fasta |
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' |
    sed '/^$/d' > ${i/_polished.fasta/_reoriented.fasta}
done

# Copy final reoriented assemblies
for i in *_polished.fasta; do
    cp ${i/_polished.fasta/_reoriented.fasta} ../FINAL_assemblies/${i/_polished/}
done


# FLYE ASSEMBLY FOR AUTOCYCLER FAILURES - any assemblies that failed Autocycler are redone using only Flye

# Assemblies that failed Autocycler:
# S02-14, S23-04, S26-51, S06-43

# Assemble with Flye
for i in *_filt1k95.fastq.gz; do
    flye -o ${i/_filt1k95.fastq.gz/_flye} \
        --threads 128 \
        --nano-hq $i \
        --read-error 0.03
done

# Rename assembly files to include sample names
for i in S*_flye; do
    for j in ${i}/*; do
        mv ${j} ${i}/${i/_flye/}_${j##*/}
    done
done

# Rename contigs using SeqKit
# https://bioinf.shenwei.me/seqkit/usage/#replace

# Generate alias files with contig name, length, coverage,
# circular (true/false) and repeat (true/false) information
for i in S*_flye; do
    grep "contig" ${i}/${i/_flye/}_assembly_info.txt |
    while read contig length cov circ repeat rest; do
        echo -e ${contig}'\t'${contig} len=${length} cov=${cov} circ=$(echo ${circ} | sed 's/Y/TRUE/g' | sed 's/N/FALSE/g') rep=$(echo ${repeat} | sed 's/Y/TRUE/g' | sed 's/N/FALSE/g')
    done > ${i}/${i/_flye/_alias.txt}
done

# Rename original assembly files
for i in S*_flye; do
    mv ${i}/${i/_flye/_assembly.fasta} ${i}/${i/_flye/_assembly_old.fasta}
done

# Replace sequence IDs using SeqKit
for i in S*_flye; do
    seqkit replace -p '^(\S+)' -r '{kv}' \
        -k ${i}/${i/_flye/_alias.txt} \
        ${i}/${i/_flye/_assembly_old.fasta} \
        --keep-key > ${i}/${i/_flye/_assembly.fasta}
done

# Polish assemblies with Medaka
for i in S*_flye; do
    medaka_consensus -t 128 \
        -i ${i/_flye/_filt1k95.fastq} \
        -d ${i}/${i/_flye/_assembly.fasta} \
        -o ${i/flye/medaka} \
        -m r1041_e82_400bps_sup_variant_v4.2.0
done

# Rename Medaka output files
for i in S*_medaka; do
    for j in ${i}/*; do
        mv ${j} ${i}/${i/_medaka/}_${j##*/}
    done
done

# Rename contig sequence IDs
# First create alias files with updated sequence lengths after Medaka polishing
for i in S*_medaka; do
    grep ">" ${i}/${i/_medaka/}_consensus.fasta |
    while read line; do
        grep "\<${line/>/}\>" ${i/medaka/flye}/${i/_medaka/}_assembly_info.txt |
        while read contig length cov circ repeat rest; do
            echo -e ${contig}'\t'${contig} len=$(echo "$(grep "\<${line/>/}\>" ${i}/${i/_medaka/}_consensus.fasta -A1 | tail -1 | wc -c) - 1" | bc) cov=${cov} circ=$(echo ${circ} | sed 's/Y/TRUE/g' | sed 's/N/FALSE/g') rep=$(echo ${repeat} | sed 's/Y/TRUE/g' | sed 's/N/FALSE/g')
        done >> ${i}/${i/_medaka/_alias.txt}
    done
done

# Rename original consensus files
for i in S*_medaka; do
    mv ${i}/${i/_medaka/_consensus.fasta} ${i}/${i/_medaka/_consensus_old.fasta}
done

# Replace sequence IDs using SeqKit
# AWK converts FASTA to single-line format; sed removes blank lines created by AWK
for i in S*_medaka; do
    seqkit replace -p '^(\S+)' -r '{kv}' \
        -k ${i}/${i/_medaka/_alias.txt} \
        ${i}/${i/_medaka/_consensus_old.fasta} \
        --keep-key |
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' |
    sed '/^$/d' > ${i}/${i/_medaka/_consensus.fasta}
done

# Copy polished Flye assemblies to the final assembly directory
# Rename headers to match the assembly naming convention and reorder contigs by length
for i in *_consensus.fasta; do
    grep ">" $i |
    while read line; do
        echo "$line" |
        while IFS=' ' read num len cov circ rep; do
            echo ">${i/_flye.fasta}_${num/>/} length=${len/len=/} ${circ/circ/circular}" &&
            grep -A1 "$line" $i | tail -1
        done |
        sed 's/ circular=FALSE//g'
    done |
    seqkit sort --by-length --reverse |
    awk '/^>/ {printf("\n%s\n",$0);next; } { printf("%s",$0);}  END {printf("\n");}' |
    sed '/^$/d' > ../FINAL_assemblies/${i/_consensus/}
done

# Manually correct contig numbers in FASTA headers


# FINAL ASSEMBLY CURATION

# Remove contigs <500 bp manually
# Further manual changes (details in supplementary text of manuscript):
# - Remove S05-13 contigs (2, 4 and 7) from S05-01
# - Split S10-20 into two genomes:
#   S10-20.1 (contigs 1 and 4)
#   S10-20.2 (contigs 2 and 3)


# GENOME QUALITY CONTROL WITH CHECKM

checkm lineage_wf -t128 --pplacer_threads 64 -x fasta FINAL_assemblies/ checkm_output

checkm qa -o 2 -t128 --tab_table -f genomes_checkm_qa.tsv lineage.ms ./


# TAXONOMIC CLASSIFICATION WITH GTDB-TK

gtdbtk classify_wf \
    --cpus 128 \
    --pplacer_cpus 64 \
    -x fasta \
    --genome_dir FINAL_assemblies/ \
    --out_dir gtdbk_output/


# EXTRACT GTDB CLASSIFICATION NAMES TO HIGHEST LEVEL OF VALID NAME

cut -f1,2 gtdbtk.bac120.summary.tsv |
while IFS=$'\t' read bin classification; do
    echo ${classification} |
    while IFS=$';' read domain phylum class order family genus species; do
        if [[ $domain = *"Unclassified"* ]]; then
            echo -e $bin'\t'"u"'\t'"$(echo $domain | cut -f2)"'\t'$classification
        else if [ ! -z "$(echo  $species | sed 's/s__//g')" ] && [[ $species != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $species | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $genus | sed 's/g__//g')" ] && [[ $genus != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $genus | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $family | sed 's/f__//g')" ] && [[ $family != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $family | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $order | sed 's/o__//g')" ] && [[ $order != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $order | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $class | sed 's/c__//g')" ] && [[ $class != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $class | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $phylum | sed 's/p__//g')" ] && [[ $phylum != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $phylum | sed 's/__/\t/g')"'\t'$classification
        else if [ ! -z "$(echo  $domain | sed 's/d__//g')" ] && [[ $domain != *[0-9]* ]]; then
            echo -e $bin'\t'"$( echo $domain | sed 's/__/\t/g')"'\t'$classification
        fi ; fi ; fi ; fi ; fi ; fi ; fi ; fi
    done
done > gtdbtk.names.tsv


# IDENTIFY ANTIMICROBIAL RESISTANCE GENES WITH AMRFINDERPLUS

for i in *fasta; do
    amrfinder --threads 128 -n $i --plus > ../amrfinder_out/${i/.fasta/_amrfinder_plus}
done

for i in *_amrfinder_plus; do
    cut -f6,9,10,11,12 $i > ${i}_cut
done


# ANNOTATE GENOMES WITH BAKTA

for i in *fasta; do
    bakta --db ~/db/bakta-v6 \
        --output ../bakta_results/${i/.fasta/}_bakta \
        --prefix ${i/.fasta/} \
        --threads 128 \
        --keep-contig-headers $i
done


# IDENTIFY MGEs WITH GENOMAD

for i in *fasta; do
    genomad end-to-end -t 64 \
        $i \
        ../genomad_output/${i/.fasta/} \
        ~/db/genomad_db-v1.9/
done


#############
# WGS PLOTS
#############

# Split all contigs into individual FASTA files
for i in ../assemblies/*fasta; do
    grep ">" $i |
    cut -d" " -f1 |
    sed 's/>//g' |
    while read contig; do
        grep -A1 "\<$contig\>" $i > fastas/${contig}.fasta
    done
done

# Generate AMRFinderPlus, Bakta and CONJScan outputs in one directory

# Run Bakta on individual contigs
for i in *fasta; do
    bakta --db ~/db/bakta-v6 \
        --output bakta_out/${i/.fasta/}_bakta \
        --prefix ${i/.fasta/} \
        --threads 64 \
        --keep-contig-headers $i
done

# Run AMRFinderPlus on individual contigs
for i in *fasta; do
    amrfinder --threads 128 -n $i --plus \
        -o amrfinder_out/${i/.fasta/_amrfinder_plus}
done

# Run CONJScan on individual contigs
for i in *fasta; do
    macsyfinder --db-type ordered_replicon \
        --sequence-db bakta_out/${i/.fasta/}_bakta/${i/.fasta/.faa} \
        --models CONJScan/Plasmids all \
        -w 64 \
        -o conjscan_out/${i/.fasta/_conjscan}
done


# COPY REQUIRED FILES INTO MAP_FILES

for i in *fasta; do
    cp amrfinder_out/${i/.fasta/_amrfinder_plus} map_files/ &&
    cp bakta_out/${i/.fasta/}_bakta/${i/.fasta/.tsv} map_files/ &&
    cp conjscan_out/${i/.fasta/_conjscan}/best_solution.tsv map_files/${i/.fasta/_conjscan_best_solution.tab}
done

cd map_files/

# Remove empty lines from all files in map_files/
for i in *; do
    sed -i -r '/^\s*$/d' $i
done


# GENERATE ANNOTATION FILES

for i in *.tsv; do

    # AMR genes
    grep -v "Gene symbol" ${i/.tsv/_amrfinder_plus} |
    grep "AMR" |
    cut -f19 |
    while read arg; do
        grep "${arg}" ${i} |
        cut -f6,7 |
        while read locus gene; do
            echo -e ${locus}'\t'"ARG"'\t'${gene}
        done
    done |
    sort |
    uniq > ${i/.tsv/_annotation_full} &&

    # Biocide resistance genes
    grep -v "Gene symbol" ${i/.tsv/_amrfinder_plus} |
    grep "STRESS" |
    grep "BIOCIDE" |
    cut -f19 |
    while read biocide; do
        grep "${biocide}" ${i} |
        cut -f6,7 |
        while read locus gene; do
            echo -e ${locus}'\t'"STRESS-BIOCIDE"'\t'${gene}
        done
    done |
    sort |
    uniq >> ${i/.tsv/_annotation_full} &&

    # Metal resistance genes
    grep -v "Gene symbol" ${i/.tsv/_amrfinder_plus} |
    grep "STRESS" |
    grep "METAL" |
    cut -f19 |
    while read metal; do
        grep "${metal}" ${i} |
        cut -f6,7 |
        while read locus gene; do
            echo -e ${locus}'\t'"STRESS-METAL"'\t'${gene}
        done
    done |
    sort |
    uniq >> ${i/.tsv/_annotation_full} &&

    # Heat stress genes
    grep -v "Gene symbol" ${i/.tsv/_amrfinder_plus} |
    grep "STRESS" |
    grep "HEAT" |
    cut -f19 |
    while read heat; do
        grep "${heat}" ${i} |
        cut -f6,7 |
        while read locus gene; do
            echo -e ${locus}'\t'"STRESS-HEAT"'\t'${gene}
        done
    done |
    sort |
    uniq >> ${i/.tsv/_annotation_full} &&

    # Conjugation genes
    tail -n +6 ${i/.tsv/_conjscan_best_solution.tab} |
    while read contig locus gene rest; do
        echo -e ${locus}'\t'"CONJUGATION"'\t'${gene}
    done >> ${i/.tsv/_annotation_full} &&

    # Transposases
    grep -i "transposase" $i |
    cut -f6,8 |
    while IFS=$'\t' read locus gene; do
        echo -e ${locus}'\t'"TRANSPOSASE"'\t'${gene}
    done >> ${i/.tsv/_annotation_full} &&

    # Generate annotation CSV
    cut -f1,2 ${i/.tsv/_annotation_full} |
    sed 's/\t/,/g' > ${i/.tsv/_annotation.csv}

done


# GENERATE DETAILS FILES

# Extract new name, length, species, and sink information
for i in *tsv; do
    name=${i/.tsv/} &&
    isolate=${name%%_*} &&
    sink=${name%%-*} &&
    species=$(grep "\<${isolate}\>" ~/sink_samp/isolates/ALL_isolates/gtdbtk_output/gtdbtk.names.tsv | cut -f3) &&
    length=$(head -1 ../${i/.tsv/.fasta} | cut -d" " -f2 | cut -d"=" -f2) &&
    circular=$(if [[ "$(head -1 ../${i/.tsv/.fasta} | cut -d" " -f3)" == "circular=true" ]]; then echo "circular"; else echo "linear"; fi) &&
    new_name=$(grep "\<${name}\>" new_names.txt | cut -f2) &&
    echo -e ${name},${length},${species},${sink},${isolate},${circular},${new_name} \
        > ${i/.tsv/_details.csv}
done


# COPY REQUIRED FILES FOR R ANALYSIS

for i in *tsv; do
    cp $i contig_plots_data/ &&
    cp ${i/.tsv/_details.csv} contig_plots_data/ &&
    cp ${i/.tsv/_annotation.csv} contig_plots_data/ &&
    cp ../${i/.tsv/.fasta} contig_plots_data/
done

#generate WGS plot figures with WGS_plots.R script in R


################
# ANI ANALYSIS
################

# Compare all genomes using fastANI
# Complete contigs were split into chromosomes and plasmids (individual FASTA files).
# Text files contain paths to each FASTA file: $(pwd)/[file_name]

fastANI --ql list_chromosomes.txt --rl list_chromosomes.txt \
    -o fastani_chromosomes.txt -t 128

fastANI --ql list_plasmids.txt --rl list_plasmids.txt \
    -o fastani_plasmids.txt -t 128 --fragLen 2000

# Remove directory paths from output files
sed -i 's!/pub57/gregmc/sink_samp/isolates/NEW_assemblies/ani_comparisons/chromosome/!!g' fastani_chromosomes.txt

sed -i 's!/pub57/gregmc/sink_samp/isolates/NEW_assemblies/ani_comparisons/plasmid/!!g' fastani_plasmids.txt

# Remove FASTA extensions
sed -i 's/.fasta//g' fastani_*.txt

# Generate lists of unique chromosome and plasmid names
cut -f1 fastani_plasmids.txt |
    sort |
    uniq > uniq_plasmids

cut -f1 fastani_chromosomes.txt |
    sort |
    uniq > uniq_chrom

# Extract GTDB classifications
cut -f1,3 ../../gtdbk_output/gtdbtk.names.tsv > classifications


# CHROMOSOME ANI HEATMAP

# Generate ANI files for each chromosome
cat uniq_chrom |
while read i; do
    awk -F '\t' '$1 == "'${i}'"' fastani_chromosomes.txt |
        cut -f2,3 > anis/ani_chrom/${i}_ani
done

cd anis/ani_chrom

# Generate heatmap columns
for i in *_ani; do
    cat ../../uniq_chrom |
    while read name; do
        cat $i |
        while IFS=$'\t' read contig ani; do
            if [[ "${contig}" == "${name}" ]]; then
                echo -e ${name}'\t'${ani}
            else
                echo -e ${name}'\t'"0"
            fi
        done |
        sort -r |
        uniq |
        grep -m1 "\<${name}\>"
    done > column_${i}
done

# Add GTDB classifications
mkdir with_classifications

for i in S*_ani; do
    sink=${i%%_*} &&
    (grep "$sink" ../../classifications | sed 's/\s/_/g' &&
        cut -f2 column_$i) > with_classifications/heatmap_${i}
done

# Generate heatmap row labels
(
    echo ""
    cat ../../uniq_chrom |
    while read line; do
        grep "${line%%_*}" ../../classifications |
            sed 's/\s/_/g'
    done
) > with_classifications/heatmap_list

cd with_classifications/

(echo paste heatmap_list && for i in heatmap_S* ; do echo $i ; done && echo "| sed 's/\t/,/g' > heatmap_ani_chrom-class.csv") | sed ':a;N;$!ba;s/\n/ /g' > command.txt

parallel -j 1 < command.txt


# PLASMID ANI HEATMAP

# Generate ANI files for each plasmid
cat uniq_plasmids |
while read i; do
    awk -F '\t' '$1 == "'${i}'"' fastani_plasmids.txt |
        cut -f2,3 > anis/ani_plas/${i}_ani
done

cd anis/ani_plas

# Generate heatmap columns
for i in *_ani; do
    cat ../../uniq_plasmids |
    while read name; do
        cat $i |
        while IFS=$'\t' read contig ani; do
            if [[ "${contig}" == "${name}" ]]; then
                echo -e ${name}'\t'${ani}
            else
                echo -e ${name}'\t'"0"
            fi
        done |
        sort -r |
        uniq |
        grep -m1 "\<${name}\>"
    done > column_${i}
done

# Add GTDB classifications
mkdir with_classifications

for i in S*_ani; do
    sink=${i%%_*} &&
    (echo ${i/_ani/}--$(grep "$sink" ../../classifications | cut -f2 | sed 's/\s/_/g') &&
        cut -f2 column_$i) > with_classifications/heatmap_${i}
done

# Generate heatmap row labels
(
    echo ""
    (
        cat ../../uniq_plasmids |
        while read i; do
            echo ${i}--$(grep "${i%%_*}" ../../classifications | cut -f2 | sed 's/\s/_/g')
        done
    )
) > with_classifications/heatmap_list

cd with_classifications/

(echo paste heatmap_list && for i in heatmap_S* ; do echo $i ; done && echo "| sed 's/\t/,/g' > heatmap_ani_plas-class.csv") | sed ':a;N;$!ba;s/\n/ /g' > command.txt

parallel -j 1 < command.txt

#generate heatmap figures with WGS_ani_heatmaps.R script in R 
