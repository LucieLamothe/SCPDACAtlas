#The goal of this script is to reformat the MarkerDB do the correct format for sctype tool. 

MarkerDB = read.csv("~/projects/pancreas_deconv_data/results/20260206/marker_list/MarkerDB.csv") 

compartments = levels(as.factor(MarkerDB$compartment))

genes_by_compartment <- lapply(compartments, function(x) {
  MarkerDB[MarkerDB$compartment == x, ]$gene
})

# Convert the list into data frame, sctype format
genes_df <- data.frame(
  cellName = compartments,
  geneSymbolmore1 = sapply(genes_by_compartment, function(genes) paste(genes, collapse = ", "))
)


unique_comp_level <- unique(MarkerDB[, c("compartment", "level","ancestor_compartment")])
unique_comp_level$level_ancestor_compartment = paste0(unique_comp_level$level," - ",unique_comp_level$ancestor_compartment)
unique_comp_level$level = NULL
unique_comp_level$ancestor_compartment = NULL

compartment_levels <- setNames(unique_comp_level$level_ancestor_compartment,unique_comp_level$compartment )

genes_df$tissueType <- compartment_levels[genes_df$cellName]

genes_df$geneSymbolmore2 <- ""

genes_df <- genes_df[, c("tissueType", "cellName", "geneSymbolmore1","geneSymbolmore2")]

# write.csv(genes_df,"results/20240209/tmp/reformat_gene_markers.txt",row.names = F)

library(openxlsx)

# Pancreas

liver_idx = which(stringr::str_detect(genes_df$cellName, "liver"))
genes_df_pancreas = genes_df[-liver_idx,]

# Save the data frame as an Excel file
write.xlsx(genes_df_pancreas, "~/projects/pancreas_deconv_data/results/20260206/marker_list/reformated_MarkerDB_sctype.xlsx", rowNames = FALSE)

# Metastases

# cancer_idx = which(genes_df$cellName %in% c("epithelium","classic","classic_type_a","classic_type_b","basal","basal_type_a","basal_type_b"))
# liver_idx = which(stringr::str_detect(genes_df$cellName , "liver"))
# genes_df_met = rbind(genes_df[cancer_idx,],genes_df[liver_idx,])
# 
# 
# write.xlsx(genes_df_met, "~/projects/pancreas_deconv_data/results/20260206/marker_list/reformated_MarkerDB_met.xlsx", rowNames = FALSE)

