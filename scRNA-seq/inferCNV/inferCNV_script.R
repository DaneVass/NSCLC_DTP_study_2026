# https://www.bioconductor.org/packages/release/bioc/manuals/infercnv/man/infercnv.pdf
# https://www.youtube.com/watch?v=-qOcHAavZT8
# T0
infercnv_obj = infercnv::CreateInfercnvObject(
				      raw_counts_matrix="DV01_inferCNV/T0_H358_data/counts_matrix_t0_h358.tsv",
				        annotations_file="DV01_inferCNV/T0_H358_data/T0_h358_annot_file.tsv",
				        delim="\t",
					  gene_order_file="DV01_inferCNV/cr_go.tsv",
					  ref_group_names=NULL#ref_group_names=c("Microglia/Macrophage","Oligodendrocytes (non-malignant)")
					  )

out_dir = tempfile()
infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1,  # use 1 for smart-seq, 0.1 for 10x-genomics
                             out_dir="output_dir",  # dir is auto-created for storing outputs
                             cluster_by_groups=T,   # cluster
                             denoise=T,
                             HMM=T
                             )

# Disease
infercnv_obj = infercnv::CreateInfercnvObject(
				      raw_counts_matrix="Disease_H358_data/counts_matrix_disease_h358.tsv",
				        annotations_file="Disease_H358_data/Disease_h358_annot_file.tsv",
				        delim="\t",
					  gene_order_file="DV01_inferCNV/cr_go.tsv",
					  ref_group_names=NULL#ref_group_names=c("Microglia/Macrophage","Oligodendrocytes (non-malignant)")
					  )

infercnv_obj = infercnv::run(infercnv_obj,
                             cutoff=0.1,  # use 1 for smart-seq, 0.1 for 10x-genomics
                             out_dir="output_dir_Disease",  # dir is auto-created for storing outputs
                             cluster_by_groups=T,   # cluster
                             denoise=T,
                             HMM=T
                             )
