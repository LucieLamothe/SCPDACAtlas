## 00

00_create_seurat_object.R calls ~/Datas/projects/pancreas_deconv_data/src/create_rds_function.R

Outputs are stored in projects/pancreas_deconv_data/data_2024/

### usage: 
	Rscript 00_create_seurat_object.R --args "<id_dataset_1>" "<id_dataset_2>" ... 
	Rscript 00_create_seurat_object.R --args "lin_w_2020" "oh_k_2023" "steele_n_2020" "schalck_a_2022" "werba_g_2023" "zhang_s_2023" "moncada_r_2020" "peng_k_2019" "schlesinger_y_2020" "wang_l_2023" "raghavan_s_2021" "baron_m_2016" "kim_s_2024"  "lee_j_2021" "csy_m_2019" "carpenter_e_2023" "kemp_s_2021" "chen_j_2023" "lander_v_2023" "belle_j_2025" > log

## Snakemake


snakemake -k --cores 5  -s Snakefile.smk -np

In the Snakefile rule the sectiosn "ressources" are used when calling the Snakemake from a super computer. 


## marker_list

generate_MarkerDB.Rmd generated MarkerDB.csv, a table with all the marker used in the folowing annotation script. 

## sctype_annotation

reformat_gene_markers.R reformats MarkerDB.csv into and xlsx, readable by sctype. 

## 01

01_preprocessing.R, filters unwanted cells due to low quality or sequencing errors and peforms scaling and normalization of the data.
01.1_preprocessing_qc.R, creates plot to vizualize the filtration.

outputs are stored in the result/20250123/01_preprocessing_output

## 02 Annotation

Takes output from 01 rds files and run it through annotation script. All scripts annotate the cells hierarchically using MarkerDB (see above)

02.1_fgsea_annotation.Rmd
02.2_sctype_annotation.Rmd
02.3_jasmine_annotation.Rmd
02.4_scsorter_annotation.Rmd
02.5_aucell_annotation.Rmd

All scripts output and html file with vizualisation (step by step annotations and final) , and rds sotring the seurat object and a csv with the metadata. 

## 03 Consensus annotation 

03_consensus_annotation.Rmd

Combines annotation from the 5 annotation methods and create a consensus annotation along with descriptive plots. Ouputs a csv metadata for each dataset with all the annotations. 


## 04 reduce and pool

04_reduce_and_pool.Rmd

Merge the new metadata with the expression data in a seurat object, reduced to only annotated cells and saved separately and all pooled together. 


## 05 plots

05.1_plot_per_ds.Rmd

UMAP of consensus annotated cells + violin plot per datasets. 


## Integration 

06_harmony_int.Rmd

Integation with Harmony of all datasets (reduced from scrip 04)


## generate dag 

snakemake --rulegraph -s SUBSET_Snakefile_Rmd.smk > dag.dot
dot -Tpng dag.dot > rulegraph.png
dot -Tpdf dag.dot > rulegraph.pdf

