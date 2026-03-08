#!/bin/bash
#SBATCH --nodes=1
#SBATCH --ntasks=2
#SBATCH --job-name=disambiguate
#SBATCH --time=01-00:00:00
#SBATCH --mem=2GB
#SBATCH --mail-type=ALL
#SBATCH --output='logs/%x.%j.out'
#SBATCH --error='logs/%x.%j.err'

# Author: Henrietta Holze
# Date:   08/07/2024
  
module purge
source activate ngs-disambiguate

sample_name=$1
lane=$2
outdir=$3

ngs_disambiguate --version

ngs_disambiguate --aligner bwa \
  -s ${sample_name}_${lane} \
  -o $outdir/disambiguate/ \
  --no-sort \
  $outdir/align_human_hmf_ref/${sample_name}_${lane}.bwa_human.name_sorted.bam $outdir/align_mouse_ref/${sample_name}_${lane}.bwa_mouse.name_sorted.bam
