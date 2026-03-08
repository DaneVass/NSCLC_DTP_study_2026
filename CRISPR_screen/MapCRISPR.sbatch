#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --partition=rhel_short
#SBATCH --mem-per-cpu=10G
#SBATCH --time=0-2:00:00
#SBATCH --output=logs/CRISPRmap%j.stdout
#SBATCH --mail-type=END
#SBATCH --job-name="CRISPRmap"


module load cutadapt/2.1
module load bowtie2/2.3.4.1
module load fastqc/0.11.6
module load samtools/1.17

bname=`basename $1 _R1_001.fastq.gz`
outdir=$2
ref=$3

fastqc -o ${outdir}/fastqc/ $1

cutadapt -g "CTTGTGGAAAGGACGAAACACCG...GTTTAAGAGCTATGCTGGAAACAG;max_error_rate=0.2" -o ${outdir}/trimmed_fastqs/${bname}.trim.fq $1

fastqc -o ${outdir}/trimmed_fastqs/ ${outdir}/trimmed_fastqs/${bname}.trim.fq

bowtie2 --no-head -p 8 -t -x $ref -U ${outdir}/trimmed_fastqs/${bname}.trim.fq -S ${outdir}/alignment/${bname}.mapped.sam

# Filtering out mutli-aligning reads
sed '/XS:/d' ${outdir}/alignment/${bname}.mapped.sam > ${outdir}/alignment/${bname}.unique.sam

rm ${outdir}/alignment/${bname}.mapped.sam

# Extracting column 2 of the file (sgRNA names)
cut -f3 ${outdir}/alignment/${bname}.unique.sam > ${outdir}/mapped_guides/${bname}.mappedGuides.txt

# Counting occurences of each sgRNA
sort ${outdir}/mapped_guides/${bname}.mappedGuides.txt | uniq -c > ${outdir}/guide_counts/${bname}.guideCounts.txt

