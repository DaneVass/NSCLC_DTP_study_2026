#!/bin/bash

#SBATCH --ntasks=12
#SBATCH --job-name="oncoanalyzer"
#SBATCH --time=2-00:00:00
#SBATCH --mail-type=ALL
#SBATCH --mem=256G
#SBATCH --output="./logs/%x.%j.out"  # lets call the file "<jobID>"
#SBATCH --error="./logs/%x.%j.err"  # lets call the file "<jobID>"

#module purge
module load nextflow/23.04.1
module load singularity/3.7.3

# Peter Mac joint directory for singularity images
# better even to add to .bashrc
export NXF_SINGULARITY_LIBRARYDIR=/config/binaries/singularity/containers_devel/nextflow
export NXF_SINGULARITY_CACHEDIR=/config/binaries/singularity/containers_devel/nextflow

# run oncoanalyser in tumor-only mode for CNV calling, force purity to 1 (after removal of host mouse)
#  -config slurm.conf,oncoanalyser_resources.conf,oncoanalyser_force_purity.conf,svprep_params.conf \


nextflow run nf-core/oncoanalyser -revision 1.0.0 \
  -profile singularity \  
  -config refdata.local.config,oncoanalyser_resources.conf,oncoanalyser_force_purity.conf \
  --genome GRCh38_hmf \
  --processes_exclude alignment \
  --mode wgts \
  --input $1 \
  --outdir /scratch/users/jhorvath/Pfizer_lungcancer/H1792_single_cell/scripts/WGS/oncoanalyser_rerun/ \
  -w /scratch/users/jhorvath/Pfizer_lungcancer/H1792_single_cell/scripts/WGS/oncoanalyser_rerun/ \
  -resume
