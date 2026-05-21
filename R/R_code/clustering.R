# Compute AMI matrix
compute_ami_matrix = function(ds, resolutions) {
  res_labels = paste0("RNA_snn_res.", resolutions)
  n = length(res_labels)
  ami_mat = matrix(NA, nrow = n, ncol = n, dimnames = list(res_labels, res_labels))
  
  for (i in 1:n) {
    for (j in i:n) {
      cl1 = ds[[res_labels[i]]][, 1]
      cl2 = ds[[res_labels[j]]][, 1]
      score = AMI(cl1, cl2)
      ami_mat[i, j] = score
      ami_mat[j, i] = score
    }
  }
  return(ami_mat)
}

# Compute VI matrix
compute_vi_matrix = function(ds, resolutions) {
  res_labels = paste0("RNA_snn_res.", resolutions)
  n = length(res_labels)
  vi_mat = matrix(NA, nrow = n, ncol = n, dimnames = list(res_labels, res_labels))
  
  for (i in 1:n) {
    for (j in i:n) {
      cl1 = ds[[res_labels[i]]][, 1]
      cl2 = ds[[res_labels[j]]][, 1]
      score = vi.dist(cl1, cl2)
      vi_mat[i, j] = score
      vi_mat[j, i] = score
    }
  }
  return(vi_mat)
}

# Find the best resolution using VI + AMI

find_best_resolution_vi_ami = function(ds, resolutions) {
  res_labels = paste0("RNA_snn_res.", resolutions)
  
  vi_mat = compute_vi_matrix(ds, resolutions)
  ami_mat = compute_ami_matrix(ds, resolutions)
  
  n = length(resolutions) - 1
  vi_vals = ami_vals = numeric(n)
  pair_names = character(n)
  
  for (i in 1:n) { 
    r1 = res_labels[i]
    r2 = res_labels[i + 1]
    
    vi_vals[i] = vi_mat[r1, r2]
    ami_vals[i] = ami_mat[r1, r2]
    pair_names[i] = paste0(resolutions[i], "_vs_", resolutions[i + 1])
  }
  
  # Filter only valid pairs (no NaNs)
  valid = !is.na(ami_vals) & !is.na(vi_vals)
  
  
  
  vi_vals = vi_vals[valid]
  ami_vals = ami_vals[valid]
  pair_names = pair_names[valid]
  
  if(length(unique(vi_vals)) == 1|| length(unique(ami_vals)) == 1){ # if all values are the same then skip the choice , take the lowest one 
    
    best_pair = strsplit(pair_names[1], "_vs_")[[1]]
    best_resolution = as.numeric(best_pair[2])
    comparison_table =   result_table = data.frame(
      Pair = pair_names,
      VI = round(vi_vals, 3),
      AMI = round(ami_vals, 3)
    )
    
  } else {
  # Normalization
  vi_norm = (vi_vals - min(vi_vals)) / (max(vi_vals) - min(vi_vals))
  ami_norm = (ami_vals - min(ami_vals)) / (max(ami_vals) - min(ami_vals))
  
  # Combined score
  combined_score = ami_norm - vi_norm
  
  best_index = which.max(combined_score)
  
  # Extract best resolution from the pair string (e.g., "0.6_vs_0.8" → 0.8)
  best_pair = strsplit(pair_names[best_index], "_vs_")[[1]]
  best_resolution = as.numeric(best_pair[2])
  
  result_table = data.frame(
    Pair = pair_names,
    VI = round(vi_vals, 3),
    AMI = round(ami_vals, 3),
    VI_norm = round(vi_norm, 3),
    AMI_norm = round(ami_norm, 3),
    Score = round(combined_score, 3)
  )
  }
  return(list(
    best_resolution = best_resolution,
    comparison_table = result_table
  ))
}



cluster_harmony = function(ds, level, ancestor_compartment,resolutions, cluster_name){ 
  
  # recompute variable features for the current subset 
  ds = suppressMessages(FindVariableFeatures(ds, nfeatures = 2000, selection.method = "vst"))
  
  # add markers of the current level/ancestor compartment to the variable features for a more fitting clustering
  markers = MarkerDB[MarkerDB$ancestor_compartment == ancestor_compartment,]$gene
  VariableFeatures(ds) = c(VariableFeatures(ds), markers)
  
  ds = suppressMessages(RunPCA(object = ds, assay = "RNA", npcs = 50))
  
  if(length(unique(ds$sample)) > 1 ){  # integration if only one sample in tge ds
    # Run harmony
    suppressMessages(
      ds <- RunHarmony(object = ds,
                       assay.use = "RNA",
                       dims = 1:50, 
                       group.by.vars = "sample", 
                       plot_convergence = FALSE  # change??
      ) )
    reduction = "harmony"
  } else {
    reduction = "pca"
  }
  
  
  
  ds = suppressMessages(FindNeighbors(ds, reduction = reduction, dims = 1:30)) 
  invisible(capture.output({
    ds = FindClusters(ds, resolution =resolutions)  #generates a new metadata field seurat_clusters, and RNA_snn_res.1 (when resolution = 1), active ident is changed to the cluster number. 
  }))
  
  print(clustree(ds, prefix = "RNA_snn_res."))
  
  # Choice of resolution 
  result = find_best_resolution_vi_ami(ds, resolutions)
  
  cat("Best resolution (AMI + VI):", result$best_resolution, "\n")
  print(result$comparison_table)
  
  chosen_res = result$best_resolution
  chosen_ident = paste0("RNA_snn_res.", chosen_res)
  
  
  # if only one cluster with best resolution chose the next resolution
  
  if (length(levels(ds[[chosen_ident]][, 1])) == 1) {
    chosen_res = resolutions[which(resolutions == chosen_res)+1] # here not testing if out of bounds /!\ 
    chosen_ident = paste0("RNA_snn_res.", chosen_res)
  }
  
  Idents(ds) = ds[[chosen_ident]][, 1]
  
  ds@misc[[paste0("best_resolution_vi_ami_cluster_level", level)]] = chosen_res # save info of chosen resolution 
  
  ds = suppressMessages(suppressWarnings(RunUMAP(ds, reduction = reduction, dims = 1:30, min.dist = 0.8, local.connectivity = 80, assay="RNA")))
  
  perplexity_value = ifelse(dim(ds)[2] < 100, 10, 30) #30 being the default value of tsne in seurat
  
  ds = suppressMessages(RunTSNE(ds, reduction = reduction, dims = 1:30, check_duplicates = FALSE,perplexity = perplexity_value ))
  
  #Rename reductions
  ds@reductions$umap_harmony = ds@reductions$umap
  ds@reductions$tsne_harmony = ds@reductions$tsne
  
  ds@meta.data[[cluster_name]] = Idents(ds)
  
  return(ds)
}



