source("~/projects/pancreas_deconv_data/results/20260206/R_code/create_rds_function.R")

library(Seurat)


### setting output dir for rds

output_dir <- "~/projects/pancreas_deconv_data/results/20260206/00_create_seurat_object_output/" 

# dataset ids are passed as arguments of the script 

args <- commandArgs(trailingOnly = TRUE)[-1] #[-1] gets rid of the first character of the vector "--args"

#loops over each data set id passed as argument and run the associated gen_rds function from the src file


for (ds_id in args) {
  gen_rds_func <- paste0("gen_rds_",ds_id)
  extract <- get(gen_rds_func)()
  print(paste0(ds_id,":"))
  print(extract) #print a small extract of the count matrix from the seurat object

}
