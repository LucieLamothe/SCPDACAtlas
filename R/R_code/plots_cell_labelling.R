## desired order ====

desired_order = c(
  "epithelium", "ductal" ,"acinar", "basal","basal_type_a", "basal_type_b", 
  "classic", "classic_type_a", "classic_type_b", 
  "endocrine", "endocrine_alpha", "endocrine_beta", "endocrine_delta", "endocrine_gamma", 
  "stroma","fibroblasts_stellates","apCAF", "myCAF", "iCAF", "PSCs_A", "PSCs_IA", "PSCs_Q", 
  "endothelium", "immune","b_cells", "t_cells", "dendritic_cells", "monocytes", "macrophages",
  "moMAC", "trMAC", "m1_macrophages", "m2_macrophages", "pi_TAM", "pt_TAM",
  "schwann", 
  "liver_kupffer",  "liver_lsecs", "liver_stellate","liver_epithelium", "liver_hepatocytes", "liver_cholangiocytes",
  "ambiguity",
  "not_assigned",
  "unknown"
)

## plot_tsne_annot ====

plot_tsne_annot = function(ds, level, ancestor_compartment,cell_labelling_method) {
  
  ds_id = ds$ds_id[1]
  md_name = paste0("annot_",cell_labelling_method,"_", level)
  plot_title = paste("TSNE -",ds_id," - ", level," - ",ancestor_compartment)
  
  present_labels = unique(as.character(ds[[md_name]][, 1]))
  color_subset = cell_type_colors[names(cell_type_colors) %in% present_labels]
  
  
  p = DimPlot(ds, reduction = "tsne", group.by = md_name, label = TRUE , cols = color_subset) + 
    ggtitle(plot_title)
  print(p) 
  
}

## plot_umap_annot ====

plot_umap_annot = function(ds, level,ancestor_compartment,cell_labelling_method ) {
  
  ds_id = ds$ds_id[1]
  md_name = paste0("annot_",cell_labelling_method,"_", level)
  plot_title = paste("UMAP -",ds_id," - ", level," - ",ancestor_compartment)
  
  present_labels = unique(as.character(ds[[md_name]][, 1]))
  color_subset = cell_type_colors[names(cell_type_colors) %in% present_labels]
  
  p = DimPlot(ds, reduction = "umap", group.by = md_name, label = TRUE, cols = color_subset) + 
    ggtitle(plot_title)
  print(p)
  
}


## plot_umap_sample ====

plot_umap_sample = function(ds) {
  
  ds_id = ds$ds_id[1]
  md_name = "sample"
  plot_title = paste("UMAP -",ds_id," - sample ")
  
  p = DimPlot(ds, reduction = "umap", group.by = md_name, label = FALSE) + 
    ggtitle(plot_title)
  print(p)
  
}


## plot_celltype_heatmap ====

plot_celltype_heatmap <- function(
    main_ds,
    annotation_col,
    desired_order,
    show_counts = TRUE
) {
  
  meta = main_ds@meta.data
  
  cell_counts = meta %>%
    dplyr::filter(!is.na(.data[[annotation_col]]) & .data[[annotation_col]] != "") %>%
    dplyr::count(
      sample_tissue = sample_tissue,
      celltype = .data[[annotation_col]]
    ) %>%
    dplyr::mutate(celltype = factor(celltype, levels = desired_order)) %>%
    dplyr::filter(!is.na(celltype))
  
  p = ggplot(cell_counts, aes(
    x = sample_tissue,
    y = celltype,
    fill = n
  )) +
    geom_tile(color = "white") +
    scale_fill_gradientn(colors = c("blue", "purple", "red")) +
    labs(
      title = "Cell counts per cell type",
      x = "sample_tissue",
      y = annotation_col,
      fill = "Count"
    ) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  if (show_counts) {
    p = p + geom_text(aes(label = n), size = 3)
  }
  
  return(p)
}

## plot_annotation_contingency ====

plot_annotation_contingency <- function(
  main_ds,
  published_col,
  annotation_col
) {

  annotation_tab = data.frame(
    pub   = main_ds[[published_col]],
    final_annot = main_ds[[annotation_col]]
  )
  contingency_df = as.data.frame(table(annotation_tab))
  
  colnames(contingency_df) <- c("pub", "final_annot", "Freq")
  contingency_df = contingency_df[contingency_df$Freq != 0, ]

  # plot with counts only
  p = ggplot(contingency_df, aes(x = pub, y = final_annot, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 3) +
    scale_fill_gradientn(colors = c("khaki","darkorange2", "red4")) +
    labs(
      x = "Published Cell Type Labels",
      y = annotation_col,
      title = paste("Comparison of Published vs", annotation_col, "Annotations"),
      fill = "Count"
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid = element_blank()
    )

  return(p)
}

## plot_annotation_alluvium ====


plot_stepwise_alluvial <- function(
  main_ds,
  annot_cols,
  desired_order,
  cell_type_colors,
  show_counts = TRUE,
  show_not_assigned = TRUE
) {


  # Identify character/factor columns only
  char_factor_cols <- main_ds@meta.data %>%
    select(all_of(annot_cols)) %>%
    select(where(~ is.character(.) || is.factor(.))) %>%
    colnames()

  #  Data prep 
  df_filtered <- main_ds@meta.data %>%
    select(all_of(annot_cols)) %>%
    {
      if (!show_not_assigned) {
        mutate(
          .,
          across(
            all_of(char_factor_cols),
            ~ na_if(.x, "not_assigned")
          ),
          across(
            all_of(char_factor_cols),
            ~ na_if(.x, "ambiguity")
          )
        )
      } else {
        .
      }
    } %>%
    filter(!if_all(everything(), is.na)) %>%
    mutate(across(all_of(annot_cols), ~ factor(.x, levels = desired_order))) %>%
    mutate(cell_id = row_number()) %>%
    pivot_longer(
      cols = all_of(annot_cols),
      names_to = "level",
      values_to = "cell_type"
    ) %>%
    mutate(
      level = factor(level, levels = annot_cols),
      axis = as.integer(level)
    )

  #  Stratum labels 
  stratum_labels <- df_filtered %>%
    group_by(axis, cell_type) %>%
    summarise(Freq = n(), .groups = "drop") %>%
    mutate(
      label = ifelse(is.na(cell_type), "NA", as.character(cell_type)),
      label = if (show_counts) paste0(label, " (", Freq, ")") else label
    )

  #  Plot 
  p <- ggplot(
    df_filtered,
    aes(
      x = axis,
      stratum = cell_type,
      alluvium = cell_id,
      y = 1,
      fill = cell_type
    )
  ) +
    geom_flow(
      stat = "alluvium",
      lode.guidance = "forward",
      alpha = 0.8,
      width = 1 / 12
    ) +
    geom_stratum(
      width = 1 / 10,
      color = "black",
      fill = "grey85"
    ) +
    scale_x_continuous(
      breaks = seq_along(annot_cols),
      labels = annot_cols,
      expand = c(.05, .05)
    ) +
    scale_fill_manual(
      values = cell_type_colors,
      na.value = "grey85"
    ) +
    theme_minimal() +
    labs(
      title = "Stepwise Alluvial Plot of Cell Annotations",
      x = "Annotation Level",
      y = "Cell Count"
    )

  p <- p +
    geom_text(
      data = stratum_labels,
      aes(
        x = axis,
        stratum = cell_type,
        label = label,
        y = Freq
      ),
      stat = "stratum",
      size = 3,
      inherit.aes = FALSE
    )

  return(p)
}


build_annotation_tree <- function(
    main_ds,
    annot_cols,
    cell_type_colors
) {
  
  df = main_ds@meta.data[, annot_cols]
  df[is.na(df)] = "NA"
  
  # Construire le chemin en supprimant les "NA" de fin
  build_path = function(row) {
    last_non_na = max(which(row != "NA"))
    levels = row[1:last_non_na]
    paste(c("root2", levels), collapse = "/")
  }
  paths = apply(df, 1, build_path)
  
  # Extraire le dernier niveau annoté pour colorer la feuille
  get_leaf_label = function(row) {
    last_non_na = max(which(row != "NA"))
    tolower(row[last_non_na])
  }
  leaf_labels = apply(df, 1, get_leaf_label)
  
  # Construire le data.frame pour as.Node
  path_df = data.frame(
    pathString = paths,
    stringsAsFactors = FALSE
  )
  
  # Stocker labels (kept exactly as in your script)
  cell_type_labels = leaf_labels
  names(cell_type_labels) = rownames(path_df)
  
  # Construire l'arbre
  tree = as.Node(path_df)
  
  # Assignation des couleurs basées sur les noms des noeuds
  tree$Do(function(node) {
    node_name = tolower(node$name)
    if (node_name %in% names(cell_type_colors)) {
      node$color = cell_type_colors[[node_name]]
    } else {
      node$color = "grey85"
    }
  })
  
  # Comptage du nombre de chemins (cellules) passant par chaque noeud
  path_counts = table(path_df$pathString)
  
  tree$Do(function(node) {
    node_path_str = paste(node$path, collapse = "/")
    matching_paths = names(path_counts)[
      startsWith(names(path_counts), node_path_str)
    ]
    matching_counts = path_counts[matching_paths]
    node$cell_count = sum(matching_counts)
  })
  
  # Style des noeuds avec comptage dans le label
  SetNodeStyle(
    tree,
    style = "filled",
    fillcolor = function(node) node$color,
    fontcolor = "black",
    shape = "box",
    label = function(node) {
      paste0(node$name, " (", node$cell_count, ")")
    }
  )
  
  return(tree)
}
