
############# LIBRARIES ####################
suppressMessages(library(Seurat))

set.seed(2025)


#######################################_
############# PARAMS ####################
#######################################_

prop_test = 0.15 # proportion of cells that will be left out for a test dataset
nFeature_RNA_cutoff_high = 0.99
nFeature_RNA_cutoff_low = 0.01
percent.mt_cutoff = 10
nCount_RNA_cutoff = 3
normalization.method = "LogNormalize"
scale.factor = 10000


############ FUNCTIONS ####################

preprocess <- function(ds, input_dir, output_seurat, output_qc, prop_test, nFeature_RNA_cutoff_high, nFeature_RNA_cutoff_low, percent.mt_cutoff, nCount_RNA_cutoff, normalization.method, scale.factor){
  
  
  # add metadata column for mitochondrial gene percentage
  ds[["percent.mt"]] <- PercentageFeatureSet(ds, pattern = "^MT-")
  
  #handling cells that have nFeature_RNA = 0 resulting in an "NaN" (not a number) value in the percent.mt field
  idx_nan<- which(ds@meta.data$percent.mt == "NaN")
  ds@meta.data$percent.mt[idx_nan] <- 0
  
  
  # get cells id before filtration (nf = no filter)
  cells_nf <- colnames(ds)

  # Compute ratio 
  # "The number of genes per UMI for each cell is quite easy to calculate, and we will log10 transform the result for better comparison between samples". from Harvard training course
  #ratio <- log10(ds$nFeature_RNA) / log10(ds$nCount_RNA)
  # ds@meta.data[names(ratio[ratio == min(ratio)]),] # check metadata of cell with min ratio
  # ds@meta.data[names(ratio[ratio == max(ratio)]),] # check metadata of cell with max ratio
  # Harvard traning course Harvard : filtering out cells with ratio < 0.8 = removing cell with high number of reads and low number of genes detected
  
  

  #Filter
  # Cells with low number of detected genes or low nb of total RNA reads are filtered out (seurat tutorial default parameters)  
  # Cells with high number of detected genes are filtered out ("Cell doublets or multiplets may exhibit an aberrantly high gene count" , seurat tutorial default parameters)  
  # cell with percentage of mito gene too high (sign of dying cells). Choice filter 10%: DOI: 10.1093/bioinformatics/btaa751 
  
  # in seurat tutorial the value chosen for cutoff correspond approximately to the 99th quantile and 1st quantile.  
  q_high=quantile(ds$nFeature_RNA,nFeature_RNA_cutoff_high)
  q_low=quantile(ds$nFeature_RNA,nFeature_RNA_cutoff_low)
  
  # get qc felter info before subseting 
  
  #an error is raised if no cells are in the subset, error is caught and replace and fill the variable with NULL
  cells_low_RNA <- tryCatch(
    expr = colnames(subset(ds, subset = nFeature_RNA <= q_low & percent.mt < percent.mt_cutoff)),
    error = function(e) {
      cells_low_RNA <- NULL  
    } 
  )
  cells_high_RNA <- tryCatch(
    expr = colnames(subset(ds, subset = nFeature_RNA >= q_high & percent.mt < percent.mt_cutoff)),
    error = function(e) {
      cells_high_RNA <- NULL  
    } 
  )
  cells_low_RNA_mito <- tryCatch(
    expr = colnames(subset(ds, subset = nFeature_RNA <= q_low & percent.mt >= percent.mt_cutoff)),
    error = function(e) {
      cells_low_RNA_mito <- NULL  
    } 
  )
  cells_high_RNA_mito <- tryCatch(
    expr = colnames(subset(ds, subset = nFeature_RNA >= q_high & percent.mt >= percent.mt_cutoff)),
    error = function(e) {
      cells_high_RNA_mito <- NULL  
    } 
  )
  cells_mito <- tryCatch(
    expr =  colnames(subset(ds, subset = nFeature_RNA > q_low & nFeature_RNA < q_high & percent.mt >= percent.mt_cutoff)),
    error = function(e) {
      cells_mito <- NULL  
    } 
  )
  
  cells_low_gene <- tryCatch(
    expr = colnames(subset(ds, subset = nCount_RNA <= nCount_RNA_cutoff & nFeature_RNA > q_low & nFeature_RNA < q_high & percent.mt < percent.mt_cutoff)),
    error = function(e) {
      cells_low_gene <- NULL  
    } 
  )
  
 # filter the ds 
  ds <- subset(ds, subset = nFeature_RNA > q_low & nFeature_RNA < q_high & nCount_RNA > nCount_RNA_cutoff & percent.mt < percent.mt_cutoff)
  
  # get cells id after filtration (f = filtered)
  cells_f <- colnames(ds)
  
  # Normalize and scale data 
  ds <- suppressMessages(NormalizeData(ds,normalization.method = normalization.method ,scale.factor = scale.factor)) # params in vignette
  ds <- suppressMessages(ScaleData(ds , vars.to.regress = "percent.mt"))
   

  # #create qc df for 1.1 script
  df <- data.frame(ds_id=ds_id,
             # cells_nf=length(cells_nf),
             cells_f=length(cells_f),
             # cells_fo=length(cells_nf)-length(cells_f), # fo = filtered out
             cells_low_RNA = length(cells_low_RNA),
             cells_high_RNA = length(cells_high_RNA),
             cells_low_RNA_mito  = length(cells_low_RNA_mito),
             cells_high_RNA_mito = length(cells_high_RNA_mito),
             cells_mito = length(cells_mito),
             cells_low_gene = length(cells_low_gene)
             )
  
  # validation qc numbers, check if  number total of cells cells_n is equal to the sum of all filtered out and kept cells
  if (length(cells_nf) != sum(c(length(cells_low_RNA),length(cells_high_RNA),length(cells_low_RNA_mito),length(cells_high_RNA_mito),length(cells_mito),length(cells_low_gene),length(cells_f))))
    {
    stop(paste("number total of cells",cells_nf," is not equal to the sum of all filtered out and kept cells"))
  }
  
  metadata = ds@meta.data

  cells_test = sample(Cells(ds), round(length(Cells(ds))*prop_test))
  cells_train = setdiff(Cells(ds), cells_test)
  test = subset(ds, cells = cells_test)
  train =  subset(ds, cells = cells_train)
  
  #export rds 
  saveRDS(train,file = output_seurat)
  saveRDS(test,file = output_seurat_test)
  
  saveRDS(df, file = output_qc )
  write.csv(metadata, file = output_md)
  
  print(paste0("preprocessing ",ds_id," DONE"))
  
}



#######################################_
############# DATAs ####################
#######################################_

### setting output dir for rds


# ds_id = "lin_w_2020"
# ds_id ="werba_g_2023"
# ds_id = "peng_k_2019"
# output_seurat="/home/lamothlu/projects/pancreas_deconv_data/results/20260206/01_preprocessing_output/01_peng_k_2019_subset.rds"
# output_seurat="/home/lamothlu/projects/pancreas_deconv_data/results/20260206/01_preprocessing_output/01_{ds}*subset.rds"
# output_qc="/home/lamothlu/projects/pancreas_deconv_data/results/20260206/01_preprocessing_output/01*{ds}*qc_subset.rds"
# output_md="/home/lamothlu/projects/pancreas_deconv_data/results/20260206/01_preprocessing_output/01*{ds}_metadata_subset.csv"
# input_dir <- "/home/lamothlu/projects/pancreas_deconv_data/results/20260206/00_ds_subset/"
# ds <- readRDS(paste0(input_dir,"00_",ds_id,"_subset.rds"))


# dataset id is passed as arguments of the script
args <- commandArgs(trailingOnly = TRUE)
ds_id=args[1]
input_ds= args[2]
output_seurat=args[3] # output defined for snakemake
output_seurat_test=args[4] # output defined for snakemake
output_qc=args[5]# output defined for snakemake
output_md=args[6]# output defined for snakemake


######################################_
############# MAIN #####################
######################################_

ds <- readRDS(input_ds)

preprocess(ds, input_dir, output_seurat, output_qc, prop_test, nFeature_RNA_cutoff_high, nFeature_RNA_cutoff_low, percent.mt_cutoff, nCount_RNA_cutoff, normalization.method, scale.factor)

