#!/bin/bash

#SBATCH --nodes=1
#SBATCH --ntasks=24
#SBATCH --job-name=bartab_barcodeseq
#SBATCH --time=00-2:00:00
#SBATCH --mem=64GB
#SBATCH --mail-type=ALL
#SBATCH --output='logs/%x.%j.out'
#SBATCH --error='logs/%x.%j.err'

#### Load modules ####
# Clean environment
module purge
# load modules
module load nextflow/23.04.1
#module load singularity/3.7.3

# running bartab v1.3.1

NXF_SINGULARITY_LIBRARYDIR=/dawson_genomics/Projects/bartools_bartab_paper/singularity/

nextflow run /scratch/users/jhorvath/Pfizer_lungcancer/BARtab/BARtab.nf \
  -profile singularity \
  -params-file ./bartab_231206_barcode_seq.yaml \
  -w "/scratch/users/jhorvath/Pfizer_lungcancer/barcode-seq_analysis/bartab_231206_rerun/" \
  -resume
