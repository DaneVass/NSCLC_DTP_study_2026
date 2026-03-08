#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --job-name=bwa_mouse
#SBATCH --time=02-23:00:00
#SBATCH --mem=32GB
#SBATCH --mail-type=ALL
#SBATCH --output='logs/%x.%j.out'
#SBATCH --error='logs/%x.%j.err'

# Author: Jakub Horvath
# Date:   28/06/2024
# 
# Description: Align WGS samples from DV01 T0 and tumor samples from 3 cell lines to mouse genome. 
#              To then remove mouse contamination with XenofilteR. 
# Input: Mouse bwa reference index, WGS fastq files


#### Load modules ####
# Clean environment
module purge
# load modules
module load bwa
module load samtools

#### CLI parameters
# sample name, e.g. H1792_M13
# lane, e.g. L001
reads_fwd=$1
reads_rev=$2
sample_name=$3
lane=$4
out_dir=$5

REFERENCE="/data/reference/dawson_labs/genomes/mm10/Mus_musculus.GRCm38.dna.toplevel.fa"
threads=4

#### Align fastq files to concatenated mouse human reference genome and compress
echo "Align $reads_fwd and $reads_rev"
echo "$sample_name $lane"
echo "Reference genome $REFERENCE"
echo "Output directory: $out_dir"

mkdir -p out_dir

bwa mem -t $threads \
  -R "@RG\tID:${sample_name}.${lane}\tSM:${sample_name}" \
  $REFERENCE \
  $reads_fwd $reads_rev |\
samtools sort -n -@$threads -o ${out_dir}/${sample_name}_${lane}.bwa_mouse.name_sorted.bam -

# name sort alignments for disambiguate to remove mouse contamination
