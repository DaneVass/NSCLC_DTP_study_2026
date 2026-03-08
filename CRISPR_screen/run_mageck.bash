#!/bin/bash

mkdir -p map_outs/mageck_counts

module purge
module load mageck/0.5.9
module load scipy/0.17.0
module load R/4.2.0

WORK_DIR=$1

# VEH vs eDTP
mageck test -k ${WORK_DIR}/all_guideCounts.txt -t SR09-H3122-eDTP_pooled -c SR09-H3122-VEH_pooled -n map_outs/mageck_counts/H3122_eDTP_vs_VEH --pdf-report --keep-tmp

# eDTP vs lDTP
mageck test -k ${WORK_DIR}/all_guideCounts.txt -t SR09-H3122-lDTP_pooled -c SR09-H3122-eDTP_pooled -n map_outs/mageck_counts/H3122_eDTP_vs_lDTP --pdf-report --keep-tmp

# DMSO vs LOR IC30 D14
mageck test -k ${WORK_DIR}/all_guideCounts.txt -t SR09-H3122-VEH_pooled -c SR09-H3122-invivoT0_pooled -n map_outs/mageck_counts/H3122_VEH_vs_invivoT0 --pdf-report --keep-tmp

