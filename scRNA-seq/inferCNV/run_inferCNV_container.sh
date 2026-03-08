module load apptainer
apptainer exec -e -B `pwd` infercnv-1.20.0.simg  Rscript inferCNV_script_CHRIS_DATA.R

