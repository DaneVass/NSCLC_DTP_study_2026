#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --job-name=bwa_mem2_human
#SBATCH --time=00-23:00:00
#SBATCH --mem=32GB
#SBATCH --mail-type=ALL
#SBATCH --output='logs/%x.%j.out'
#SBATCH --error='logs/%x.%j.err'

# Author: Jakub Horvath 
# Date:   28/06/2024
# 
# Description: Align WGS samples from SR07 T0 and tumor samples from 3 cell lines to human genome (Hartwig Medical Foundation, nf-core/oncoanalyzer). 
#              So I can then run oncoanalyzer pipeline after removing mouse contamination with XenofilteR. 
# Input: Human bwa-mem2 reference index, WGS fastq files


#### Load modules ####
# Clean environment
module purge
# load modules
module load singularity/3.7.3

#### CLI parameters
# sample name, e.g. H1792_M13
# lane, e.g. L001
reads_fwd=$1
reads_rev=$2
sample_name=$3
lane=$4
out_dir=$5

fastq_dir=${reads_fwd%/*}

threads=4
DAT_DIR=""

#### Align fastq files to human genome
oncoanalyzer_img="/config/binaries/singularity/containers_devel/nextflow/mulled-v2-4dde50190ae599f2bb2027cb2c8763ea00fb5084:4163e62e1daead7b7ea0228baece715bec295c22-0"
ref_indir="${DAT_DIR}/preprocessed_data/WGS/oncoanalyzer/prepare_reference/reference_data/1.0.0/20240628_154003/"
bwa_mem2_index="${DAT_DIR}/bwa-mem2_index_2.2.1/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna"

singularity exec \
    -B $ref_indir \
    -B $out_dir \
    -B $fastq_dir \
    $oncoanalyzer_img /bin/bash -c "bwa-mem2 mem \
        -Y \
        -K 100000000 \
        -R '@RG\tID:${sample_name}.${lane}\tSM:${sample_name}' \
        -t ${threads} \
        ${bwa_mem2_index} \
        $reads_fwd \
        $reads_rev | \

        sambamba view \
            --sam-input \
            --format bam \
            --nthreads ${threads} \
            -o ${out_dir}/${sample_name}_${lane}.bwa_human.bam \
            /dev/stdin"

# > ${out_dir}/${sample_name}_${lane}_bwa_output.sam
# ${out_dir}/${sample_name}_${lane}_bwa_output.sam"

#rm ${out_dir}/${sample_name}_${lane}_bwa_output.sam

# name sort alignments for disambiguate to remove mouse contamination
# use same samtools version for both human and mouse to sort. Name sorting is not 100% same in sambamba and samtools from what I can tell. 
module load samtools
samtools sort -n -@$threads -o ${out_dir}/${sample_name}_${lane}.bwa_human.name_sorted.bam ${out_dir}/${sample_name}_${lane}.bwa_human.bam
# clean up unsorted alignment
rm ${out_dir}/${sample_name}_${lane}.bwa_human.bam

