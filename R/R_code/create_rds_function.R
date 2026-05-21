# 1) MTX format



## LIN ====

gen_rds_lin_w_2020 = function(){
  
  data_set_id = "lin_w_2020"
  
  # setting up the data directory
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  # capturing all pt file in variable, in the right order if the file are names correctly
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_pt.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_pt.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_pt.*_features.tsv"))
  
  # Initialize seurat object for merge with the first datset file
  
  mtx =  paste0(data_dir, mtx_files[1])
  cells = paste0(data_dir,cells_files[1])
  features = paste0(data_dir, features_files[1])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  lin = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_pt_1"))
  #add metadata
  lin@meta.data["tissue"] = "pt"
  lin@meta.data["sample"] = "pt_1"
  lin@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4] 
  lin@meta.data["sampling_procedure"] = "surgery" # info coming from associated doi 
  
  
  # Merge all patients/sample into one seurat object
  # primary tumor
  
  for (i in 2:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_pt_",i)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
    #add metadata
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] = paste0("pt_",i)
    lin@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4] 
    lin@meta.data["sampling_procedure"] = "surgery" # info coming from associated doi 
    
    lin = merge(x = lin ,y = SeuratObject)
  }
  
  # capturing all met file in variable
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_met.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_met.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_.*_met.*_features.tsv"))
  
  
  
  for (i in 1:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_met_",i)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
    SeuratObject@meta.data["tissue"] = "met"
    SeuratObject@meta.data["sample"] = paste0("met_",i)
    original_sample = strsplit(basename(mtx), "_")[[1]][4] 
    SeuratObject@meta.data["original_sample"] = original_sample
    SeuratObject@meta.data["met_tissue"] = "liver"
    SeuratObject@meta.data["sampling_procedure"] = "biopsy" # info coming from associated doi 
    
    if (original_sample == "Y00014" ){ # info coming from https://www.weizmann.ac.il/sites/3CA/pancreas
      SeuratObject@meta.data["met_tissue"] = "omentum"
    }else{
      SeuratObject@meta.data["met_tissue"] = "liver"
    }
    
    
    lin = merge(x = lin ,y = SeuratObject)
  }
  
  lin@meta.data["ds_id"] = data_set_id
  lin@meta.data["published_annotation"] = "NA"
  lin@meta.data["dataset_accession_code"] = "GSE154778"
  lin@meta.data["database"] = "Gene Expression Omnibus"
  lin@meta.data["associated_doi"] = "https://doi.org/10.1186/s13073-020-00776-9"
  lin@meta.data["patient"] = "NA"
  lin@meta.data["filtration"] = "NA"
  lin@meta.data["sequencing_technology"] = "10XGenomics"
  lin@meta.data["genomics_10X_version"] = "v2"
  lin@meta.data["treatment"] = "NA"
  
  sample_sex = c( # info from database
    "met_1" = "M",
    "met_2" = "M",
    "met_3" = "M",
    "met_4" = "F",
    "met_5" = "M",
    "met_6" = "M",
    "pt_1" = "M",
    "pt_2" = "F",
    "pt_3" = "M",
    "pt_4" = "M",
    "pt_5" = "M",
    "pt_6" = "M",
    "pt_7" = "F",
    "pt_8" = "F",
    "pt_9" = "M",
    "pt_10" = "F"
  )
  
  lin@meta.data["sex_patient"] = sample_sex[ lin@meta.data$sample ]
  
  lin = JoinLayers(lin)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(lin, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(lin@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(lin@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## OH ====


gen_rds_oh_k_2023 = function() {
  
  data_set_id = "oh_k_2023"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_features.tsv"))
  
  # only 2 ds to merge
  
  mtx =  paste0(data_dir, mtx_files[1])
  cells = paste0(data_dir,cells_files[1])
  features = paste0(data_dir, features_files[1])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  oh = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_1"))
  oh@meta.data["tissue"] = "pt"
  oh@meta.data["sample"] = "pt_1"
  oh@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
  oh@meta.data["sex_patient"] = "F"
  
  
  mtx =  paste0(data_dir, mtx_files[2])
  cells = paste0(data_dir,cells_files[2])
  features = paste0(data_dir, features_files[2])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_2")) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
  SeuratObject@meta.data["tissue"] = "pt"
  SeuratObject@meta.data["sample"] = "pt_2"
  SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
  SeuratObject@meta.data["sex_patient"] = "M"
  
  oh = merge(x = oh ,y = SeuratObject)
  
  oh@meta.data["ds_id"] = data_set_id
  oh@meta.data["dataset_accession_code"] = "GSE231535"
  oh@meta.data["database"] = "Gene Expression Omnibus"
  oh@meta.data["associated_doi"] = "https://doi.org/10.1038/s41467-023-40895-6"
  oh@meta.data["published_annotation"] = "NA"
  oh@meta.data["patient"] = "NA"
  oh@meta.data["sampling_procedure"] = "surgery" # info coming from associated doi 
  oh@meta.data["met_tissue"] = "NA"
  oh@meta.data["treatment"] = "NA"
  oh@meta.data["filtration"] = "NA"
  oh@meta.data["sequencing_technology"] = "10XGenomics"
  oh@meta.data["genomics_10X_version"] = "v2"
  
  
  oh = JoinLayers(oh)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(oh, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(oh@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  return(oh@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## SCHALCK ====



gen_rds_schalck_a_2022 = function(){
  # This ds has "T" cells = tumoral and "U" cells = tissue from normal pancreas is referred to as “uninvolved” because it came from patients with PDAC.
  
  
  data_set_id = "schalck_a_2022"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  #"fresh" files 
  
  mtx =  paste0(data_dir,"schalck_a_2022_fresh_matrix.mtx" )
  cells = paste0(data_dir,"schalck_a_2022_fresh_barcodes.tsv")
  features = paste0(data_dir,"schalck_a_2022_fresh_features.tsv")
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  schalck  = CreateSeuratObject(counts = counts, project = paste0(data_set_id))  #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
  
  #get logical variable if the cell umi has "U"
  u_true = grepl("U" , colnames(schalck))
  
  # associate metadata to each cell
  
  schalck@meta.data[u_true,"tissue"] = "adj"
  schalck@meta.data[!u_true,"tissue"] = "pt"
  
  schalck@meta.data["sample"] = substr(colnames(schalck), start = 1, stop = 8) # the first 8 character of the barcodes are sample info eg "MDA1_T01"
  schalck@meta.data["patient"] = paste0(substr(colnames(schalck), start = 4, stop = 4),substr(colnames(schalck), start = 7, stop = 8)) # first digit is for the cohort (MAD2 ou MAD1) and 2 last digit are for the patient number in the cohort. 
  # cell type
  metadata = read.csv(paste0(data_dir,"schalck_a_2022_fresh_metadata.csv"))
  schalck@meta.data["published_annotation"] = metadata$cluster[match(colnames(schalck), metadata$barcode)] # match the barcode to the cell types
  schalck@meta.data["sampling_procedure"] = "surgery"
  barcodes = read.csv(cells)
  schalck@meta.data["original_sample"] = sub("_[^_]+$", "", Cells(schalck)[[1]]) 
  
  # "grown" files  
  
  mtx =  paste0(data_dir,"schalck_a_2022_grown_matrix.mtx" )
  cells = paste0(data_dir,"schalck_a_2022_grown_barcodes.tsv")
  features = paste0(data_dir,"schalck_a_2022_grown_features.tsv")
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  SeuratObject  = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  SeuratObject@meta.data["tissue"] = "cult"
  SeuratObject@meta.data["sample"] = substr(colnames(SeuratObject), start = 1, stop = 11) # the first 8 character of the barcodes are sample info eg "MDA1_T01"
  SeuratObject@meta.data["patient"] = paste0(substr(colnames(SeuratObject), start = 4, stop = 4),substr(colnames(SeuratObject), start = 7, stop = 8)) # first digit is for the cohort (MAD2 ou MAD1) and 2 last digit are for the patient number in the cohort. 
  #cell type 
  metadata = read.csv(paste0(data_dir,"schalck_a_2022_grown_metadata.csv"))
  SeuratObject@meta.data["published_annotation"] = metadata$cluster[match(colnames(SeuratObject), metadata$barcode)] # match the barcode to the cell types
  SeuratObject@meta.data["sampling_procedure"] = "culture"
  barcodes = read.csv(cells)
  SeuratObject@meta.data["original_sample"] = sub("_[^_]+$", "", Cells(schalck)[[1]]) 
  
  schalck = merge(x = schalck ,y = SeuratObject)
  
  schalck@meta.data["ds_id"] = data_set_id
  schalck@meta.data["filtration"] = "CD3+"
  schalck@meta.data["dataset_accession_code"] = "GSE211644"
  schalck@meta.data["database"] = "Gene Expression Omnibus"
  schalck@meta.data["associated_doi"] = "https://doi.org/10.1158/2159-8290.CD-21-1248"
  schalck@meta.data["sequencing_technology"] = "10XGenomics"
  schalck@meta.data["genomics_10X_version"] = "NA"
  schalck@meta.data["met_tissue"] = "NA"
  schalck@meta.data["treatment"] = "NA"
  schalck@meta.data["sex_patient"] = "NA"
  
  schalck = JoinLayers(schalck)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(schalck , file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(schalck@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(schalck@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## STEELE ====


gen_rds_steele_n_2020 = function(){
  # 16 patients /!\ patient 11 and 14 different naming and format
  
  data_set_id = "steele_n_2020"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  # pt
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC_TISSUE.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC_TISSUE.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC_TISSUE.*_features.tsv"))
  
  mtx =  paste0(data_dir, mtx_files[1])
  cells = paste0(data_dir,cells_files[1])
  features = paste0(data_dir, features_files[1])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  steele = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_pt_1"))
  steele@meta.data["tissue"] = "pt"
  sample = substr(mtx_files[1], start = 15, stop = nchar(mtx_files[1])-11) # get the sample from the file name in format ex "pt_1"
  steele@meta.data["original_sample"] = sample
  steele@meta.data["sample"] = paste0("pt_",strsplit(sample, "_")[[1]][3] ) 
  
  
  for (i in 2:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
    SeuratObject@meta.data["tissue"] = "pt"
    sample = substr(mtx_files[i], start = 15, stop = nchar(mtx_files[i])-11) # get the sample from the file name in format ex "pt_11A"
    SeuratObject@meta.data["original_sample"] = sample
    SeuratObject@meta.data["sample"] = paste0("pt_",strsplit(sample, "_")[[1]][3] ) 
    
    steele = merge(x = steele ,y = SeuratObject)
  }
  
  # create seurat object for the only .h5 file , patient 14 and 16
  
  counts = Read10X_h5(paste0(data_dir,data_set_id,"_PDAC_TISSUE_14_matrix.h5"))
  SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents(), this patient will be 17.
  SeuratObject@meta.data["tissue"] = "pt"
  SeuratObject@meta.data["sample"] = "pt_14"
  SeuratObject@meta.data["original_sample"] = "_PDAC_TISSUE_14"
  
  steele = merge(x = steele ,y = SeuratObject)
  
  counts = Read10X_h5(paste0(data_dir,data_set_id,"_PDAC_TISSUE_16_matrix.h5"))
  SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents(), this patient will be 17.
  SeuratObject@meta.data["tissue"] = "pt"
  SeuratObject@meta.data["sample"] = "pt_16"
  SeuratObject@meta.data["original_sample"] = "PDAC_TISSUE_16"
  
  steele = merge(x = steele ,y = SeuratObject)
  
  # now for the normal adjacent tissue
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*AdjNorm_TISSUE.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*AdjNorm_TISSUE.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*AdjNorm_TISSUE.*_features.tsv"))
  
  for (i in 1:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
    SeuratObject@meta.data["tissue"] = "adj"
    sample = substr(mtx_files[i], start = 15, stop = nchar(mtx_files[i])-11)
    SeuratObject@meta.data["original_sample"] = sample
    SeuratObject@meta.data["sample"] = paste0("pt_",strsplit(sample, "_")[[1]][3] ) 
    
    steele = merge(x = steele ,y = SeuratObject)
  }
  
  
  steele@meta.data["ds_id"] = data_set_id
  steele@meta.data["patient"] = "NA"
  steele@meta.data["published_annotation"] = "NA"
  steele@meta.data["dataset_accession_code"] = "GSE155698"
  steele@meta.data["database"] = "Gene Expression Omnibus"
  steele@meta.data["associated_doi"] = "https://doi.org/10.1038/s43018-020-00121-4"
  steele@meta.data["filtration"] = "NA"
  steele@meta.data["sequencing_technology"] = "10XGenomics"
  steele@meta.data["genomics_10X_version"] = "NA"
  steele@meta.data["sampling_procedure"] = "surgery"
  steele@meta.data["met_tissue"] = "NA"
  steele@meta.data["treatment"] = "naive"
  steele@meta.data["sex_patient"] = "NA"
  
  steele = JoinLayers(steele)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(steele, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(steele@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(steele@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
  
}



## WERBA ====


gen_rds_werba_g_2023 = function(){
  # 27 patient samples from pt or met and, treated and untreated. 
  
  data_set_id = "werba_g_2023"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_features.tsv"))
  
  # get patient id in each category for metadata, see metadata.csv file 
  
  pt_untreated = c(4,5,7,9,13,15,19,20,22,23,26)
  pt_treated = c(3,6,8,10,12,14)
  met_untreated = c(1,2,11,16,18,21,24,25,27)
  met_treated = c(17)
  
  
  mtx =  paste0(data_dir, mtx_files[met_treated[1]])
  cells = paste0(data_dir,cells_files[met_treated[1]])
  features = paste0(data_dir, features_files[met_treated[1]])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  werba = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  werba@meta.data["tissue"] = "met"
  werba@meta.data["treatment"] = "treated"
  werba@meta.data["sample"] = paste0("met_",met_treated[1])
  werba@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
  werba@meta.data["met_tissue"] = "liver"
  werba@meta.data["sampling_procedure"] = "biopsy"
  
  # one loop for each category of patient (tissue and treatment)
  
  for (i in pt_untreated) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["treatment"] = "naive"
    SeuratObject@meta.data["sample"] = paste0("pt_",pt_untreated[i])
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
    SeuratObject@meta.data["met_tissue"] = "NA"
    SeuratObject@meta.data["sampling_procedure"] <- ifelse(
      SeuratObject$original_sample %in% c("P09","P13","P20","P22","P26"),
      "biopsy",
      "surgery"
    )
    
    werba = merge(x = werba ,y = SeuratObject)
  }
  
  for (i in pt_treated) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["treatment"] = "treated"
    SeuratObject@meta.data["sample"] = paste0("pt_",pt_treated[i])
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
    SeuratObject@meta.data["met_tissue"] = "NA"
    SeuratObject@meta.data["sampling_procedure"] <- ifelse(
      SeuratObject$original_sample %in% c("P06","P12"),
      "biopsy",
      "surgery"
    )
    
    
    werba = merge(x = werba ,y = SeuratObject)
  }
  
  for (i in met_untreated) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "met"
    SeuratObject@meta.data["treatment"] = "naive"
    SeuratObject@meta.data["sample"] = paste0("met_",met_untreated[i])
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
    SeuratObject@meta.data["met_tissue"] = "liver"
    SeuratObject@meta.data["sampling_procedure"] = "biopsy"
    
    werba = merge(x = werba ,y = SeuratObject)
  }
  
  werba@meta.data["ds_id"] = data_set_id
  werba@meta.data["patient"] = "NA"
  werba@meta.data["published_annotation"] = "NA"
  werba@meta.data["dataset_accession_code"] = "GSE205013"
  werba@meta.data["database"] = "Gene Expression Omnibus"
  werba@meta.data["associated_doi"] = "https://doi.org/10.1038%2Fs41467-023-36296-4"
  werba@meta.data["published_annotation"] = "NA"
  werba@meta.data["filtration"] = "NA"
  werba@meta.data["sequencing_technology"] = "10XGenomics"
  werba@meta.data["genomics_10X_version"] = "v3"
  werba@meta.data["sex_patient"] = "NA"
  
  werba = JoinLayers(werba)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(werba, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(werba@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(werba@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
  
}


## ZHANG ====



gen_rds_zhang_s_2023 = function(){
  
  data_set_id = "zhang_s_2023"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  
  #  pt 
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*YF_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*YF_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*YF_features.tsv"))
  
  
  #initialize
  
  mtx =  paste0(data_dir, mtx_files[1])
  cells = paste0(data_dir,cells_files[1])
  features = paste0(data_dir, features_files[1])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  zhang = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  zhang@meta.data["tissue"] = "pt"
  patient = substr(mtx_files[1], start = 18, stop = 18 )
  zhang@meta.data["patient"] = patient
  zhang@meta.data["sample"] = paste0("pt_",patient)
  zhang@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
  zhang@meta.data["met_tissue"] = "NA"
  
  
  for (i in 2:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    patient = substr(mtx_files[i], start = 18, stop = 18 )
    SeuratObject@meta.data["patient"] = patient
    SeuratObject@meta.data["sample"] = paste0("pt_",patient)
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
    SeuratObject@meta.data["met_tissue"] = "NA"
    
    zhang = merge(x = zhang ,y = SeuratObject)
  }
  
  #  met 
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZY_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZY_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZY_features.tsv"))
  
  
  
  
  for (i in 1:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "met"
    patient = substr(mtx_files[i], start = 18, stop = 18 )
    SeuratObject@meta.data["patient"] = patient
    SeuratObject@meta.data["sample"] = paste0("met_",patient)
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
    SeuratObject@meta.data["met_tissue"] = "liver"
    
    zhang = merge(x = zhang ,y = SeuratObject)
  }
  
  #  norm 
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZC_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZC_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*ZC_features.tsv"))
  
  
  
  
  for (i in 1:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "adj"
    patient = substr(mtx_files[i], start = 18, stop = 18 )
    SeuratObject@meta.data["patient"] = patient
    SeuratObject@meta.data["sample"] = paste0("adj_",patient)
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
    SeuratObject@meta.data["met_tissue"] = "NA"
    
    zhang = merge(x = zhang ,y = SeuratObject)
  }
  
  zhang@meta.data["ds_id"] = data_set_id
  zhang@meta.data["dataset_accession_code"] = "GSE197177"
  zhang@meta.data["database"] = "Gene Expression Omnibus"
  zhang@meta.data["associated_doi"] = "https://doi.org/10.1038/s41467-023-40727-7"
  zhang@meta.data["published_annotation"] = "NA"
  zhang@meta.data["filtration"] = "NA"
  zhang@meta.data["sequencing_technology"] = "10XGenomics"
  zhang@meta.data["genomics_10X_version"] = "NA"
  zhang@meta.data["sampling_procedure"] = "surgery"
  zhang@meta.data["sampling_procedure"] <- ifelse(
    zhang$original_sample == "Case4_ZY",
    "biopsy",
    zhang$sampling_procedure
  )
  
  
  zhang@meta.data["treatment"] = "no" # coming from associated doi
  zhang@meta.data["sex_patient"] = "NA"
  
  
  
  zhang = JoinLayers(zhang)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(zhang, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(zhang@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(zhang@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
  
}



## KIM ====


gen_rds_kim_s_2024 = function() {
  
  data_set_id = "kim_s_2024"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_features.tsv"))
  
  # only 2 ds to merge
  
  mtx =  paste0(data_dir, mtx_files[1])
  cells = paste0(data_dir,cells_files[1])
  features = paste0(data_dir, features_files[1])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  kim = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_1"))
  
  kim@meta.data["tissue"] = "pt"
  kim@meta.data["sample"] = "pt_1"
  kim@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
  
  
  # Merge all patients/sample into one seurat object
  
  for (i in 2:length(mtx_files)) {
    mtx =  paste0(data_dir, mtx_files[i])
    cells = paste0(data_dir,cells_files[i])
    features = paste0(data_dir, features_files[i])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_pt_",i)) #project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents()
    #add metadata
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] = paste0("pt_",i)
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:5],collapse = "_")
    
    
    kim = merge(x = kim ,y = SeuratObject)
  }
  
  kim@meta.data["ds_id"] = data_set_id
  kim@meta.data["dataset_accession_code"] = "GSE194247"
  kim@meta.data["database"] = "Gene Expression Omnibus"
  kim@meta.data["associated_doi"] = "https://doi.org/ 10.1186/s13073-024-01287-7"
  kim@meta.data["published_annotation"] = "NA"
  kim@meta.data["patient"] = "NA"
  kim@meta.data["filtration"] = "CD45-"
  kim@meta.data["met_tissue"] = "NA"
  kim@meta.data["treatment"] = "untreated"
  kim@meta.data["sex_patient"] = "NA"
  kim@meta.data["sequencing_technology"] = "10XGenomics"
  kim@meta.data["genomics_10X_version"] = "v1"
  kim@meta.data["sampling_procedure"] = "NA"
  
  kim = JoinLayers(kim)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line 
  
  saveRDS(kim, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(kim@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  return(kim@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}

## LEE ====

gen_rds_lee_j_2021 = function(){
  
  data_set_id = "lee_j_2021"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  # pt 
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_P.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_P.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,"_P.*_features.tsv"))
  
  
  mtx =  paste0(data_dir, mtx_files[[1]])
  cells = paste0(data_dir,cells_files[[1]])
  features = paste0(data_dir, features_files[[1]])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  lee = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  lee@meta.data["tissue"] = "pt"
  lee@meta.data["sample"] =  "pt_1"
  lee@meta.data["original_sample"] = strsplit(mtx_files[[1]], "_")[[1]][4] 
  
  for (i in 2:length(mtx_files)) {
    
    mtx =  paste0(data_dir, mtx_files[[i]])
    cells = paste0(data_dir,cells_files[[i]])
    features = paste0(data_dir, features_files[[i]])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] =  paste0("pt_",i)
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]  
    SeuratObject@meta.data["met_tissue"] = "NA"
    
    lee = merge(x = lee ,y = SeuratObject)
  }
  
  # met 
  
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*M.*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*M.*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*M.*_features.tsv"))
  
  for (i in 1:length(mtx_files)) {
    
    mtx =  paste0(data_dir, mtx_files[[i]])
    cells = paste0(data_dir,cells_files[[i]])
    features = paste0(data_dir, features_files[[i]])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    
    SeuratObject@meta.data["tissue"] = "met"
    SeuratObject@meta.data["sample"] =  paste0("met_",i)
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4] 
    
    sample_met = c( # info from database
      "LiM" = "liver",
      "LuM" = "lung",
      "VM" = "vagina"
    )
    
    SeuratObject@meta.data["met_tissue"] = sample_met[SeuratObject@meta.data$original_sample]
    
    lee = merge(x = lee ,y = SeuratObject)
  }
  
  
  lee@meta.data["ds_id"] = data_set_id
  lee@meta.data["dataset_accession_code"] = "GSE156405"
  lee@meta.data["database"] = "Gene Expression Omnibus"
  lee@meta.data["associated_doi"] = "https://doi.org/10.1158/1078-0432.CCR-20-3925"
  lee@meta.data["published_annotation"] = "NA"
  lee@meta.data["filtration"] = "NA"
  lee@meta.data["sequencing_technology"] = "10XGenomics"
  lee@meta.data["genomics_10X_version"] = "NA"
  lee@meta.data["sampling_procedure"] = "biopsy"
  
  lee@meta.data["patient"] = "NA"
  lee@meta.data["treatment"] = "NA"
  lee@meta.data["sex_patient"] = "NA"
  
  lee = JoinLayers(lee)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line
  
  saveRDS(lee, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(lee@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(lee@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
}



## KEMP ====

gen_rds_kemp_s_2021 = function(){
  
  data_set_id = "kemp_s_2021"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_matrix.mtx"))
  cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_barcodes.tsv"))
  features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_features.tsv"))
  
  
  mtx =  paste0(data_dir, mtx_files[[1]])
  cells = paste0(data_dir,cells_files[[1]])
  features = paste0(data_dir, features_files[[1]])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  kemp = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  kemp@meta.data["tissue"] = "met"
  kemp@meta.data["sample"] =  "met_1"
  kemp@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:6],collapse = "_")
  
  for (i in 2:length(mtx_files)) {
    
    mtx =  paste0(data_dir, mtx_files[[i]])
    cells = paste0(data_dir,cells_files[[i]])
    features = paste0(data_dir, features_files[[i]])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    
    SeuratObject@meta.data["tissue"] = "met"
    SeuratObject@meta.data["sample"] =  paste0("met_",i)
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(basename(mtx), "_")[[1]][4:6],collapse = "_")
    
    kemp = merge(x = kemp ,y = SeuratObject)
  }
  
  kemp@meta.data["ds_id"] = data_set_id
  kemp@meta.data["dataset_accession_code"] = "GSE158356"
  kemp@meta.data["database"] = "Gene Expression Omnibus"
  kemp@meta.data["associated_doi"] = "https://doi.org/10.26508/lsa.202000935"
  kemp@meta.data["published_annotation"] = "NA"
  kemp@meta.data["filtration"] = "NA"
  kemp@meta.data["sequencing_technology"] = "10XGenomics"
  kemp@meta.data["genomics_10X_version"] = "NA"
  kemp@meta.data["sampling_procedure"] = "biopsy"
  kemp@meta.data["patient"] = "NA"
  kemp@meta.data["met_tissue"] = "liver"
  kemp@meta.data["treatment"] = "NA"
  kemp@meta.data["sex_patient"] = "NA"
  
  kemp = JoinLayers(kemp)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line
  
  saveRDS(kemp, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(kemp@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(kemp@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## CHEN ====


gen_rds_chen_j_2023 = function(){
  
  data_set_id = "chen_j_2023"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  mtx_files_adj = list.files(path = data_dir, pattern=paste0(data_set_id,".*ADJ.*_matrix.mtx"))
  cells_files_adj = list.files(path = data_dir, pattern=paste0(data_set_id,".*ADJ.*_barcodes.tsv"))
  features_files_adj = list.files(path = data_dir, pattern=paste0(data_set_id,".*ADJ.*_genes.tsv"))
  
  
  mtx =  paste0(data_dir, mtx_files_adj[[1]])
  cells = paste0(data_dir,cells_files_adj[[1]])
  features = paste0(data_dir, features_files_adj[[1]])
  counts = ReadMtx(mtx = mtx, cells = cells, features = features)
  chen = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  chen@meta.data["tissue"] = "adj"
  chen@meta.data["sample"] =  "adj_1"
  chen@meta.data["patient"] =  "1"
  chen@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
  
  
  for (i in 2:length(mtx_files_adj)) {
    
    mtx =  paste0(data_dir, mtx_files_adj[[i]])
    cells = paste0(data_dir,cells_files_adj[[i]])
    features = paste0(data_dir, features_files_adj[[i]])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    
    SeuratObject@meta.data["tissue"] = "adj"
    SeuratObject@meta.data["sample"] =  paste0("adj_",i)
    SeuratObject@meta.data["patient"] =  i
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
    
    chen = merge(x = chen ,y = SeuratObject)
  }
  
  mtx_files_pt = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC.*_matrix.mtx"))
  cells_files_pt = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC.*_barcodes.tsv"))
  features_files_pt = list.files(path = data_dir, pattern=paste0(data_set_id,".*PDAC.*_genes.tsv"))
  
  for (i in 1:length(mtx_files_pt)) {
    
    mtx =  paste0(data_dir, mtx_files_pt[[i]])
    cells = paste0(data_dir,cells_files_pt[[i]])
    features = paste0(data_dir, features_files_pt[[i]])
    counts = ReadMtx(mtx = mtx, cells = cells, features = features)
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] =  paste("pt_",i)
    SeuratObject@meta.data["patient"] =  i
    SeuratObject@meta.data["original_sample"] = strsplit(basename(mtx), "_")[[1]][4]
    
    chen = merge(x = chen ,y = SeuratObject)
  }
  
  
  chen@meta.data["ds_id"] = data_set_id
  chen@meta.data["dataset_accession_code"] = "GSE212966"
  chen@meta.data["database"] = "Gene Expression Omnibus"
  chen@meta.data["associated_doi"] = "https://doi.org/10.3389/fonc.2023.1132424"
  chen@meta.data["published_annotation"] = "NA"
  chen@meta.data["filtration"] = "NA"
  chen@meta.data["sequencing_technology"] = "10XGenomics"
  chen@meta.data["genomics_10X_version"] = "v3"
  chen@meta.data["sampling_procedure"] = "NA"
  chen@meta.data["met_tissue"] = "NA"
  chen@meta.data["treatment"] = "untreated"
  chen@meta.data["sex_patient"] = "NA"
  
  chen = JoinLayers(chen)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line
  
  saveRDS(chen, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(chen@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(chen@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}

# 2) Count matrix format


## MONCADA ====


gen_rds_moncada_r_2020 = function(){
  
  data_set_id = "moncada_r_2020"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  
  
  counts = read.csv(paste0(data_dir,data_set_id,"_PDAC-A-indrop1.tsv"),sep ="\t", row.names = 1 )
  moncada = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_A"))
  moncada@meta.data["tissue"] = "pt"
  moncada@meta.data["patient"] = "A"
  moncada@meta.data["sample"] = "pt_1"
  moncada@meta.data["original_sample"] = "PDAC-A-indrop1"
  
  
  for (i in 2:6) { # A
    
    counts = read.csv(paste0(data_dir,data_set_id,"_PDAC-A-indrop",i,".tsv"),sep ="\t", row.names = 1 )
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_A"))#project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["patient"] = "A"
    SeuratObject@meta.data["sample"] = "pt_1"
    SeuratObject@meta.data["original_sample"] = paste0("PDAC-A-indrop",i)
    
    moncada = merge(x = moncada ,y = SeuratObject)
  }
  
  metadata = read.csv(paste0(data_dir,data_set_id,"_PDAC-A_metadata.txt"), sep = "\t")
  
  for (i in 1:3) { # B
    
    counts = read.csv(paste0(data_dir,data_set_id,"_PDAC-B-indrop",i,".tsv"),sep ="\t", row.names = 1 )
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_B"))#project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["patient"] = "B"
    SeuratObject@meta.data["sample"] = "pt_2"
    SeuratObject@meta.data["original_sample"] = paste0("PDAC-B-indrop",i)
    
    moncada = merge(x = moncada ,y = SeuratObject)
  }
  
  for (i in 1:4) { # C 
    
    counts = read.csv(paste0(data_dir,data_set_id,"_PDAC-C-indrop",i,".tsv"),sep ="\t", row.names = 1 )
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_C"))#project var sets the "active ident" in metadata. each cell will be associated with this var, check Idents() 
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["patient"] = "C"
    SeuratObject@meta.data["sample"] = "pt_3"
    SeuratObject@meta.data["original_sample"] = paste0("PDAC-C-indrop",i)
    
    
    moncada = merge(x = moncada ,y = SeuratObject)
  }
  
  moncada@meta.data["ds_id"] = data_set_id
  moncada@meta.data["dataset_accession_code"] = "GSE111672"
  moncada@meta.data["database"] = "Gene Expression Omnibus"
  moncada@meta.data["associated_doi"] = "https://doi.org/10.1038/s41587-019-0392-8"
  moncada@meta.data["published_annotation"] = "NA"
  moncada@meta.data["filtration"] = "NA"
  moncada@meta.data["sequencing_technology"] = "inDrop"
  moncada@meta.data["genomics_10X_version"] = "NA"
  moncada@meta.data["sampling_procedure"] = "surgery"
  moncada@meta.data["met_tissue"] = "NA"
  moncada@meta.data["treatment"] = "naive"
  moncada@meta.data["sex_patient"] = "NA"
  
  moncada = JoinLayers(moncada)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(moncada, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(moncada@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(moncada@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
}


## PENG ====


gen_rds_peng_k_2019 = function(){
  # metadata : N is for normal and T for tumor
  
  
  data_set_id = "peng_k_2019"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  counts = read.csv(paste0(data_dir,data_set_id,"_count-matrix.txt"),sep =" ")
  peng = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  
  
  #get logical variable if the cell umi has "N" 
  n_true = grepl("N" , colnames(peng)) 
  
  peng@meta.data[n_true,"tissue"] = "h"
  peng@meta.data[!n_true,"tissue"] = "pt"
  
  original_sample = sub("^(.*?)_.*$", "\\1", colnames(peng) )
  peng@meta.data["original_sample"] = original_sample
  peng@meta.data["sample"] = paste(peng$tissue,substr(peng$original_sample, 2, nchar(peng$original_sample)))
  peng@meta.data["patient"] = "NA" 
  metadata = read.csv(paste0(data_dir,data_set_id,"_all_celltype.txt"), sep = "\t")
  peng@meta.data["published_annotation"] = metadata$cluster[match(colnames(peng), metadata$cell.name)]
  peng@meta.data["ds_id"] = data_set_id
  peng@meta.data["dataset_accession_code"] = "PRJCA001063 "
  peng@meta.data["database"] = "Genome Sequence Archive"
  peng@meta.data["associated_doi"] = "https://doi.org/10.1038/s41422-019-0195-y"
  peng@meta.data["sequencing_technology"] = "10XGenomics"
  peng@meta.data["genomics_10X_version"] = "v2"
  peng@meta.data["sampling_procedure"] = "surgery"
  peng@meta.data["met_tissue"] = "NA"
  peng@meta.data["treatment"] = "NA"
  peng@meta.data["sex_patient"] = "NA"
  
  peng = JoinLayers(peng)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  
  saveRDS(peng, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(peng@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(peng@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
}

## SCHLESINGER ====


gen_rds_schlesinger_y_2020 = function(){
  
  data_set_id = "schlesinger_y_2020"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  counts = read.csv(paste0(data_dir,data_set_id,"_count-matrix.csv"),sep ="\t")
  schlesinger = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  schlesinger@meta.data["tissue"] = "pt"
  schlesinger@meta.data["sample"] = "pt_1"
  schlesinger@meta.data["original_sample"] = "Human PDAC"
  schlesinger@meta.data["patient"] = "NA" 
  schlesinger@meta.data["published_annotation"] = "NA"
  schlesinger@meta.data["ds_id"] = data_set_id
  schlesinger@meta.data["dataset_accession_code"] = "GSE141017"
  schlesinger@meta.data["database"] = "Gene Expression Omnibus"
  schlesinger@meta.data["associated_doi"] = "https://doi.org/10.1038/s41467-020-18207-z"
  schlesinger@meta.data["filtration"] = "NA"
  schlesinger@meta.data["sequencing_technology"] = "10XGenomics"
  schlesinger@meta.data["genomics_10X_version"] = "NA"
  schlesinger@meta.data["sampling_procedure"] = "biopsy"
  schlesinger@meta.data["met_tissue"] = "NA"
  schlesinger@meta.data["treatment"] = "NA"
  schlesinger@meta.data["sex_patient"] = "NA"
  
  schlesinger = JoinLayers(schlesinger)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(schlesinger, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(schlesinger@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(schlesinger@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
}


## WANG ====


gen_rds_wang_l_2023 = function(){
  
  data_set_id = "wang_l_2023"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  counts = read.csv(paste0(data_dir,data_set_id,"_count-matrix.txt"),sep ="\t",row.names = 1 )
  wang = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  
  # filter out blood sample 
  pdac = grepl("pdac_.*t_.*" , colnames(wang)) 
  wang = wang[,pdac]
  
  wang@meta.data["tissue"] = "pt"
  
  metadata = read.csv(paste0(data_dir,data_set_id,"_metadata.txt"), sep = "\t")
  wang@meta.data["published_annotation"] = metadata$CellType[match(colnames(wang), metadata$Cell)]
  wang@meta.data["original_sample"] = metadata$Sample[match(colnames(wang), metadata$Cell)]
  wang@meta.data["sample"] = paste0("pt_",substr(metadata$Sample[match(colnames(wang), metadata$Cell)],6,6))
  
  wang@meta.data["patient"] = "NA" 
  wang@meta.data["ds_id"] = data_set_id
  wang@meta.data["dataset_accession_code"] = "OEP003254"
  wang@meta.data["database"] = "National Omics Data Encyclopedia"
  wang@meta.data["associated_doi"] = "https://doi.org/10.1136/gutjnl-2021-326070"
  wang@meta.data["filtration"] = "CD45+"
  wang@meta.data["met_tissue"] = "NA"
  wang@meta.data["treatment"] = "NA"
  wang@meta.data["sex_patient"] = "NA"
  wang@meta.data["sequencing_technology"] = "BD Rhapsody"
  wang@meta.data["genomics_10X_version"] = "NA"
  wang@meta.data["sampling_procedure"] = "surgery"
  
  
  
  wang = JoinLayers(wang)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
  
  saveRDS(wang, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(wang@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(wang@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
  
}


## RAGHAVAN ====


gen_rds_raghavan_s_2021 = function(){
  
  data_set_id = "raghavan_s_2021"
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  counts_files_met = list.files(path = data_dir, pattern=paste0(data_set_id,".*met.*count-matrix.csv"))
  # counts_files_org = list.files(path = data_dir, pattern=paste0(data_set_id,".*organoid.*csv"))
  
  
  
  #file 1
  counts = read.csv(paste0(data_dir,counts_files_met[1]),sep =",",row.names = 1 )
  raghavan = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  raghavan@meta.data["tissue"] = "met"
  raghavan@meta.data["sample"] = "met_1"
  raghavan@meta.data["original_sample"] = "Biopsy_RawDGE_23042cells"
  raghavan@meta.data["met_tissue"] = "liver"
  
  #file 2
  counts = read.csv(paste0(data_dir,counts_files_met[2]),sep =",",row.names = 1 )
  SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  SeuratObject@meta.data["tissue"] = "met"
  SeuratObject@meta.data["sample"] = "met_2"
  SeuratObject@meta.data["original_sample"] = "Biopsy473_RawDGE_1370cells"
  SeuratObject@meta.data["met_tissue"] = "liver"
  
  # merge 2 seurat object
  raghavan = merge(x = raghavan ,y = SeuratObject)  
  
  
  # for (i in 1:length(counts_files_org)){
  #   counts = read.csv(paste0(data_dir,counts_files_org[i]),sep =",",row.names = 1 )
  #   SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  #   
  #   SeuratObject@meta.data["tissue"] = "org"
  #   SeuratObject@meta.data["sample"] = paste0("org_",i)
  #   
  #   
  #   # merge 2 seurat object
  #   raghavan = merge(x = raghavan ,y = SeuratObject)
  #   
  #   
  # }
  
  
  metadata = read.csv(paste0(data_dir,data_set_id,"_metadata.csv"), sep = ",")
  raghavan@meta.data["published_annotation"] = metadata$Coarse_Cell_Annotations[match(colnames(raghavan), metadata$NAME)]
  raghavan@meta.data["patient"] = "NA" 
  raghavan@meta.data["ds_id"] = data_set_id
  raghavan@meta.data["dataset_accession_code"] = "Microenvironment drives cell state, plasticity, and drug response in pancreatic cancer "
  raghavan@meta.data["database"] = "Single Cell Portal"
  raghavan@meta.data["associated_doi"] = "https://doi.org/10.1016/j.cell.2021.11.017"
  raghavan@meta.data["filtration"] = "NA"
  raghavan@meta.data["sequencing_technology"] = "Seq-Well"
  raghavan@meta.data["genomics_10X_version"] = "NA"
  raghavan@meta.data["sampling_procedure"] = "biopsy"
  raghavan@meta.data["treatment"] = "NA"
  raghavan@meta.data["sex_patient"] = "NA"
  
  raghavan = JoinLayers(raghavan)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line 
  
  saveRDS(raghavan, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(raghavan@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(raghavan@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30]) 
  
}


## BARON ====


gen_rds_baron_m_2016 = function(){
  
  data_set_id = "baron_m_2016"
  
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  counts_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*csv"))
  
  # initialize
  
  data_baron = read.csv(paste0(data_dir,counts_files[1]),sep ="," )
  
  columns_to_exclude = c("X", "assigned_cluster","barcode") 
  counts = data_baron[, !(names(data_baron) %in% columns_to_exclude)] # remove metadata columns from count matrix 
  rownames(counts) = paste(data_baron[,"X"],data_baron[,"barcode"],sep="_") # so we have a cell umi resembling "human1_lib2.final_cell_0412_GAACTGCCGT-CACTCCTC"
  counts = t(counts) # transpose df so feature are rows
  
  baron = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  
  baron@meta.data["sample"] = "h_1"
  baron@meta.data["published_annotation"] = data_baron$assigned_cluster
  baron@meta.data["original_sample"] = strsplit(basename(counts_files[1]), "_")[[1]][4]
  
  
  
  for (i in 2:length(counts_files)) { 
    
    data_baron = read.csv(paste0(data_dir,counts_files[i]),sep ="," )
    columns_to_exclude = c("X", "assigned_cluster","barcode") 
    counts = data_baron[, !(names(data_baron) %in% columns_to_exclude)] # remove metadata columns from count matrix 
    rownames(counts) = paste(data_baron[,"X"],data_baron[,"barcode"],sep="_") # so we have a cell umi resembling "human1_lib2.final_cell_0412_GAACTGCCGT-CACTCCTC"
    counts = t(counts) # transpose df so feature are rows
    
    
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    SeuratObject@meta.data["sample"] = paste0("h_",i)
    SeuratObject@meta.data["published_annotation"] = data_baron$assigned_cluster
    SeuratObject@meta.data["original_sample"] = strsplit(basename(counts_files[i]), "_")[[1]][4]
    
    baron = merge(x = baron ,y = SeuratObject)
  }
  
  baron@meta.data["tissue"] = "h"
  baron@meta.data["patient"] = "NA" 
  baron@meta.data["ds_id"] = data_set_id
  baron@meta.data["dataset_accession_code"] = "GSE84133"
  baron@meta.data["database"] = "Gene Expression Omnibus"
  baron@meta.data["associated_doi"] = "https://doi.org/10.1016/j.cels.2016.08.011"
  baron@meta.data["met_tissue"] = "NA"
  baron@meta.data["treatment"] = "NA"
  baron@meta.data["filtration"] = "NA"
  baron@meta.data["sequencing_technology"] = "inDrop"
  baron@meta.data["genomics_10X_version"] = "NA"
  baron@meta.data["sampling_procedure"] = "NA" #unclear in the paper 
  
  sample_sex = c( # info from database
    "h_1" = "M",
    "h_2" = "F",
    "h_3" = "M",
    "h_4" = "F"
  )
  
  baron@meta.data["sex_patient"] = sample_sex[ baron@meta.data$sample ]
  
  baron = JoinLayers(baron)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line 
  
  saveRDS(baron, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(baron@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(baron@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30]) 
  
  
  
}




## QADIR ====

# gen_rds_qadir_m_2020 = function() {
#   
#   data_set_id = "qadir_m_2020"
#   data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
#   
#   count_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*csv"))
#   
#   counts = read.csv(paste0(data_dir,count_files[1]),sep =",")
#   
#   # fixing issue with duplicated gene names
#   duplicated_rows = counts[duplicated(counts[, 1]), 1]
#   counts = counts[!counts$X %in% duplicated_rows, ]
#   rownames(counts) = counts$X
#   counts = counts[,-1]
#   qadir = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_1"))
#   
#   qadir@meta.data["tissue"] = "h"
#   qadir@meta.data["patient"] = "NA"
#   qadir@meta.data["sample"] = "h_1"
#   qadir@meta.data["original_sample"] = strsplit(basename(count_files[1]), "_")[[1]][4]
#   
#   for (i in 2:length(count_files)) {
#   
#     counts = read.csv(paste0(data_dir,count_files[i]),sep =",")
#     # fixing issue with duplicated gene names
#     duplicated_rows = counts[duplicated(counts[, 1]), 1]
#     counts = counts[!counts$X %in% duplicated_rows, ]
#     rownames(counts) = counts$X
#     counts = counts[,-1]
#     SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id,"_",i))
#     SeuratObject@meta.data["tissue"] = "h"
#     SeuratObject@meta.data["patient"] = "NA"
#     SeuratObject@meta.data["sample"] = paste0("h_",i)
#     SeuratObject@meta.data["original_sample"] = strsplit(basename(count_files[i]), "_")[[1]][4]
#     
#     
#     qadir = merge(x = qadir ,y = SeuratObject)
#   }
# 
# 
#   qadir@meta.data["ds_id"] = data_set_id
#   qadir@meta.data["dataset_accession_code"] = "GSE131886"
#   qadir@meta.data["database"] = "Gene Expression Omnibus"
#   qadir@meta.data["associated_doi"] = "https://doi.org/10.1073/pnas.1918314117"
#   qadir@meta.data["published_annotation"] = "NA"
#   UPDATE qadir@meta.data["filtration"] = "NA" # "ALK3+ Cells" and  "CD90-/ALK3bright+ cells"
#   qadir@meta.data["sequencing_technology"] = "10XGenomics"
#   UPDATEqadir@meta.data["sampling_procedure"] = "NA" # maybe cell culture? 
#   # Single cell RNA sequencing analysis of human exocrine pancreas-derived CD90-/ALK3bright+ cells. Flow cytometry and live-cell sorting of ALK3bright+ Live CD90-/ALK3bright+ cells from 3 non-diabetic human donors were sorted and cryopreserved.  from , but I have caf and stellates in consensus and basal wtf? 
#   # from sup data appendix p 13 B. SUPPLEMENTAL METHODS 
#   # "Exocrine tissue isolation and tissue culture" - "Pancreata were isolated from deceased human donors" - "FACS and cryopreservation of ALK3bright+ cells for scRNAseq analysis" - ""
#   qadir@meta.data["met_tissue"] = "NA"
#   qadir@meta.data["treatment"] = "NA"
#   qadir@meta.data["sex_patient"] = "NA"
#   
#   qadir = JoinLayers(qadir) 
#   
#   saveRDS(qadir, file = paste0(output_dir,"00_",data_set_id,".rds"))
#   write.csv(qadir@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
#   return(qadir@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
# 
# }

## CSY ====


gen_rds_csy_m_2019 = function(){
  
  data_set_id = "csy_m_2019"
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  count_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*.h5"))
  
  # initialize
  
  counts = Read10X_h5(paste0(data_dir,count_files[1]))
  csy = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  csy@meta.data["tissue"] = "pt"
  csy@meta.data["sample"] = "pt_1"
  csy@meta.data["original_sample"] = strsplit(basename(count_files[1]), "_")[[1]][4]
  
  for (i in 2:length(count_files)) { 
    
    counts = Read10X_h5(paste0(data_dir,count_files[i]))
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] = paste0("pt_",i)
    SeuratObject@meta.data["original_sample"] = strsplit(basename(count_files[i]), "_")[[1]][4]
    
    csy = merge(x = csy ,y = SeuratObject)
    
  }
  
  
  csy@meta.data["ds_id"] = data_set_id
  csy@meta.data["dataset_accession_code"] = "EGAD00010001811"
  csy@meta.data["database"] = "European Genome-Phenome Archive"
  csy@meta.data["associated_doi"] = "https://doi.org/10.1038/s41588-019-0566-9"
  csy@meta.data["published_annotation"] = "NA"
  csy@meta.data["filtration"] = "NA"
  csy@meta.data["sequencing_technology"] = "10XGenomics"
  csy@meta.data["genomics_10X_version"] = "v2"
  csy@meta.data["sampling_procedure"] = "biopsy"
  csy@meta.data["patient"] = "NA"
  csy@meta.data["met_tissue"] = "NA"
  csy@meta.data["treatment"] = "NA"
  csy@meta.data["sex_patient"] = "NA"
  
  csy = JoinLayers(csy)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line 
  
  saveRDS(csy, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(csy@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  return(csy@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
  
}


## CARPENTER ====

gen_rds_carpenter_e_2023 = function(){
  
  data_set_id = "carpenter_e_2023"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  count_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*.h5"))
  
  # initialize
  
  counts = Read10X_h5(paste0(data_dir,count_files[1]))
  carpenter = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  carpenter@meta.data["tissue"] = "h"
  carpenter@meta.data["sample"] = paste("h",strsplit(count_files[[1]], "_")[[1]][4],strsplit(count_files[[1]], "_")[[1]][5],sep = "_")
  carpenter@meta.data["original_sample"] = paste(strsplit(count_files[[1]], "_")[[1]][4],strsplit(count_files[[1]], "_")[[1]][5],sep = "_")
  carpenter@meta.data["patient"] = paste("h",strsplit(count_files[[1]], "_")[[1]][4],sep = "_")
  
  for (i in 2:length(count_files)) { 
    
    counts = Read10X_h5(paste0(data_dir,count_files[i]))
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    SeuratObject@meta.data["tissue"] = "h"
    SeuratObject@meta.data["sample"] = paste("h",strsplit(count_files[[i]], "_")[[1]][4],strsplit(count_files[[i]], "_")[[1]][5],sep = "_")
    SeuratObject@meta.data["original_sample"] = paste(strsplit(count_files[[i]], "_")[[1]][4],strsplit(count_files[[i]], "_")[[1]][5],sep = "_")
    SeuratObject@meta.data["patient"] = paste("h",strsplit(count_files[[i]], "_")[[1]][4],sep = "_")
    
    carpenter = merge(x = carpenter ,y = SeuratObject)
    
  }  
  carpenter@meta.data["ds_id"] = data_set_id
  carpenter@meta.data["dataset_accession_code"] = "GSE229413"
  carpenter@meta.data["database"] = "Gene Expression Omnibus"
  carpenter@meta.data["associated_doi"] = "https://doi.org/10.1158/2159-8290.CD-23-0013"
  carpenter@meta.data["published_annotation"] = "NA"
  carpenter@meta.data["filtration"] = "NA"
  carpenter@meta.data["sequencing_technology"] = "10XGenomics"
  carpenter@meta.data["genomics_10X_version"] = "NA"
  carpenter@meta.data["sampling_procedure"] = "surgery"
  
  
  carpenter@meta.data["met_tissue"] = "NA"
  carpenter@meta.data["treatment"] = "NA"
  carpenter@meta.data["sex_patient"] = "NA"
  
  carpenter = JoinLayers(carpenter) 
  
  saveRDS(carpenter, file = paste0(output_dir,"00_",data_set_id,".rds"))
  write.csv(carpenter@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
  
  return(carpenter@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## LANDER ====

gen_rds_lander_v_2023 = function(){
  
  data_set_id = "lander_v_2023"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  count_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*.csv"))
  
  # initialize
  
  counts = t(read.csv(paste0(data_dir,count_files[1]),row.names = 1, header = T, check.names = FALSE))
  lander = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  lander@meta.data["tissue"] = "pt"
  lander@meta.data["sample"] = sub("^Pt", "pt_", paste0(strsplit(sub("\\.csv$", "", basename(count_files[1])), "_")[[1]][4:5],collapse = "_"))
  lander@meta.data["original_sample"] = paste0(strsplit(sub("\\.csv$", "", basename(count_files[1])), "_")[[1]][4:5],  collapse = "_")
  lander@meta.data["patient"] = substr(count_files[1],16,16)
  lander@meta.data["treatment"] = ifelse(
    grepl("pre", basename(count_files[1]), ignore.case = TRUE), "untreated",
    ifelse(grepl("post", basename(count_files[1]), ignore.case = TRUE), "treated", NA)
  ) 
  
  for (i in 2:length(count_files)) { 
    
    counts = t(read.csv(paste0(data_dir,count_files[i]),row.names = 1, header = T, check.names = FALSE))
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] = sub("^Pt", "pt_", paste0(strsplit(sub("\\.csv$", "", basename(count_files[i])), "_")[[1]][4:5],collapse = "_"))
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(sub("\\.csv$", "", basename(count_files[i])), "_")[[1]][4:5],  collapse = "_")
    SeuratObject@meta.data["patient"] = substr(count_files[i],17,17)
    SeuratObject@meta.data["treatment"] = ifelse(
      grepl("pre", basename(count_files[i]), ignore.case = TRUE), "untreated",
      ifelse(grepl("post", basename(count_files[i]), ignore.case = TRUE), "treated", NA)
    ) 
    
    
    
    lander = merge(x = lander ,y = SeuratObject)
    
  }  
  lander@meta.data["ds_id"] = data_set_id
  lander@meta.data["dataset_accession_code"] = "GSE207536"
  lander@meta.data["database"] = "Gene Expression Omnibus"
  lander@meta.data["associated_doi"] = "https://doi.org/10.1158/2159-8290.CD-22-0192"
  lander@meta.data["published_annotation"] = "NA"
  lander@meta.data["filtration"] = "NA"
  lander@meta.data["sequencing_technology"] = "BD Rhapsody"
  lander@meta.data["genomics_10X_version"] = "NA"
  lander@meta.data["sampling_procedure"] = "biopsy"
  
  lander@meta.data["met_tissue"] = "NA"
  lander@meta.data["sex_patient"] = "NA"
  
  lander = JoinLayers(lander) 
  
  mid = round(length(unique(lander$patient))/2)
  patients1 = 1:mid
  patients2 = mid:length(unique(lander$patient))
  lander1 = subset(lander, subset = patient %in% patients1)
  lander2 = subset(lander, subset = patient %in% patients2)
  
  
  saveRDS(lander1, file = paste0(output_dir,"00_",data_set_id,"-1.rds"))
  write.csv(lander1@meta.data,file = paste0(output_dir,"00_",data_set_id,"-1_metadata.csv"))
  saveRDS(lander2, file = paste0(output_dir,"00_",data_set_id,"-2.rds"))
  write.csv(lander2@meta.data,file = paste0(output_dir,"00_",data_set_id,"-2_metadata.csv"))
  
  return(lander@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## BELLE ====

gen_rds_belle_j_2025 = function(){
  
  data_set_id = "belle_j_2025"
  
  data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
  
  count_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*.csv"))
  
  # initialize
  
  counts = t(read.csv(paste0(data_dir,count_files[1]),row.names = 1, header = T, check.names = FALSE))
  belle = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
  belle@meta.data["tissue"] = "pt"
  belle@meta.data["sample"] = sub("^Pt", "pt_", paste0(strsplit(sub("\\.csv$", "", basename(count_files[1])), "_")[[1]][4:5],collapse = "_"))
  belle@meta.data["original_sample"] = paste0(strsplit(sub("\\.csv$", "", basename(count_files[1])), "_")[[1]][4:5],  collapse = "_")
  belle@meta.data["patient"] = substr(count_files[1],16,16)
  belle@meta.data["treatment"] = ifelse(
    grepl("pre", basename(count_files[1]), ignore.case = TRUE), "untreated",
    ifelse(grepl("post", basename(count_files[1]), ignore.case = TRUE), "treated", NA)
  ) 
  
  for (i in 2:length(count_files)) { 
    
    counts = t(read.csv(paste0(data_dir,count_files[i]),row.names = 1, header = T, check.names = FALSE))
    SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
    SeuratObject@meta.data["tissue"] = "pt"
    SeuratObject@meta.data["sample"] = sub("^Pt", "pt_", paste0(strsplit(sub("\\.csv$", "", basename(count_files[i])), "_")[[1]][4:5],collapse = "_"))
    SeuratObject@meta.data["original_sample"] = paste0(strsplit(sub("\\.csv$", "", basename(count_files[i])), "_")[[1]][4:5],  collapse = "_")
    SeuratObject@meta.data["patient"] = substr(count_files[i],16,16)
    SeuratObject@meta.data["treatment"] = ifelse(
      grepl("pre", basename(count_files[i]), ignore.case = TRUE), "untreated",
      ifelse(grepl("post", basename(count_files[i]), ignore.case = TRUE), "treated", NA)
    ) 
    
    
    
    belle = merge(x = belle ,y = SeuratObject)
    
  }  
  belle@meta.data["ds_id"] = data_set_id
  belle@meta.data["dataset_accession_code"] = "GSE255978"
  belle@meta.data["database"] = "Gene Expression Omnibus"
  belle@meta.data["associated_doi"] = "https://doi.org/10.1158/2159-8290.CD-23-0428"
  belle@meta.data["published_annotation"] = "NA"
  belle@meta.data["filtration"] = "NA"
  belle@meta.data["sequencing_technology"] = "BD Rhapsody"
  belle@meta.data["genomics_10X_version"] = "NA"
  belle@meta.data["sampling_procedure"] = "biopsy"
  
  belle@meta.data["met_tissue"] = "NA"
  belle@meta.data["sex_patient"] = "NA"
  
  belle = JoinLayers(belle) 
  
  mid = round(length(unique(belle$patient))/2)
  patients1 = 1:mid
  patients2 = mid:length(unique(belle$patient))
  belle1 = subset(belle, subset = patient %in% patients1)
  belle2 = subset(belle, subset = patient %in% patients2)
  
  saveRDS(belle1, file = paste0(output_dir,"00_",data_set_id,"-1.rds"))
  write.csv(belle1@meta.data,file = paste0(output_dir,"00_",data_set_id,"-1_metadata.csv"))
  saveRDS(belle2, file = paste0(output_dir,"00_",data_set_id,"-2.rds"))
  write.csv(belle2@meta.data,file = paste0(output_dir,"00_",data_set_id,"-2_metadata.csv"))
  
  return(belle@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30])
  
}


## STOORS ====

#When loading the whole mtx files, for each sample they all have the same exact number of cell with the same name. it seems like for each file all the cell from the other sample are present but with no data. Contrarily to the other function here we will filter the cells based on gene expressed in the cell to filter out the cells from the other samples

# gen_rds_stoors_e_2023 = function(){
# 
#   data_set_id = "stoors_e_2023"
#   
#   
#   data_dir = paste0("~/projects/datashare/sc_rnaseq_pdac/",data_set_id,"/")
#   
#   mtx_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_matrix.mtx"))
#   cells_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_barcodes.tsv"))
#   features_files = list.files(path = data_dir, pattern=paste0(data_set_id,".*_features.tsv"))
#   
# 
#   
#   mtx =  paste0(data_dir, mtx_files[[1]])
#   cells = paste0(data_dir,cells_files[[1]])
#   features = paste0(data_dir, features_files[[1]])
#   counts = ReadMtx(mtx = mtx, cells = cells, features = features)
#   stoors = CreateSeuratObject(counts = counts, project = paste0(data_set_id))
#   stoors@meta.data["tissue"] = "pt"
#   stoors@meta.data["sample"] = paste0("pt_",substr(mtx,65,66))
#   
# 
#   for (i in 2) {
#     mtx =  paste0(data_dir, mtx_files[i])
#     cells = paste0(data_dir,cells_files[i])
#     features = paste0(data_dir, features_files[i])
#     counts = ReadMtx(mtx = mtx, cells = cells, features = features)
#     SeuratObject = CreateSeuratObject(counts = counts, project = paste0(data_set_id),min.features = 200) 
#     stoors@meta.data["tissue"] = "pt"
#     stoors@meta.data["sample"] = paste0("pt_",substr(mtx,65,66))
#     
#     stoors = merge(x = stoors ,y = SeuratObject)
#   }
#   
#   stoors@meta.data["ds_id"] = data_set_id
#   stoors@meta.data["patient"] = "NA"
#   
#   meta_data = read.table(paste0(data_dir,"eusfnb_annotations.txt"),header = T, sep = "\t")
#   
#   ct_md = meta_data$cell_type_specific
#   names(ct_md) = meta_data$cell_id
#   
#   
#   seurat_obj = AddMetaData(seurat_obj, metadata = ct_md, col.name = "cell_type")
#   
#   stoors = JoinLayers(stoors)   # this prevents the duplication of layers from the merge() function in seurat v5 causing issues down the line  (03)
#   
#   saveRDS(stoors, file = paste0(output_dir,"00_",data_set_id,".rds"))
#   write.csv(stoors@meta.data,file = paste0(output_dir,"00_",data_set_id,"_metadata.csv"))
#   
#   return(stoors@assays$RNA$counts[c("CREB3L1", "MARCO", "VCAN"), 1:30] )
#   
# }
