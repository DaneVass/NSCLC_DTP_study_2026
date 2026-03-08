#!/bin/bash

#SBATCH --ntasks=5
#SBATCH --job-name="scenic"
#SBATCH --time=06:00:00
#SBATCH --mail-type=ALL,TIME_LIMIT_80
#SBATCH --mail-user=jakub.horvath@petermac.org
#SBATCH --mem=64G
#SBATCH --partition=prod_short
#SBATCH --output="./logs/scenic-%j.out"
#SBATCH --error="./logs/scenic-%j.err"

# this was run on PAWSEY, needs to be adapted to PMC cluster paths

source /home/jhorvath/.bashrc
micromamba activate /scratch/pawsey1172/jhorvath/SCENIC/scenic_env/
module load singularity/3.11.4-mpi
WORK_PATH="./"

nextflow run aertslab/SCENICprotocol \
    -profile singularity \
    --loom_input SR05.loom \
    --loom_output results.loom \
    --TFs tfs_list.txt \
    --motifs motifs-v9-nr.hgnc-m0.001-o0.0.tbl \
    --db hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather \
    --pyscenic_container pyscenic_0.9.19.sif \
    -w $WORK_PATH \
    --num_workers 20 \
    --threads 20 \
    --resume
