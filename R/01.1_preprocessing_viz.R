
############# LIBRARIES ####################
library(Seurat)
library(tidyverse)
library(reshape2)

############ FUNCTIONS ####################

concatenate_df <- function(ds_id,input_dir){

    df <- readRDS(file = paste0(input_dir,"01_",ds_id[1],"_qc.rds"))
  
  for (i in 2:length(ds_id)) {

    new_df <- readRDS(file = paste0(input_dir,"01_",ds_id[i],"_qc.rds"))

    df <- rbind(df,new_df)
  }
  return(df)
}

generate_plot_filters <- function(df){
  
  variable_order <- c("cells_high_RNA","cells_high_RNA_mito","cells_mito","cells_low_RNA_mito","cells_low_RNA","cells_low_gene","cells_f")
  
  # Reshape the data for plotting using tidyr::pivot_longer
  df_long <- df %>%
    pivot_longer(cols = matches("cells_"), names_to = "variable", values_to = "value")

  # Define custom colors
  custom_colors <- c( "#882255", "#AA4499", "#CC6677", "#DA831A", "#DDCC77","#88CCEE","#117733")
  
  # Plot
  ggplot(df_long, aes(x = ds_id, y = value, fill = factor(variable, levels = variable_order))) + 
    geom_bar(stat = "identity", position = "stack") +
    scale_fill_manual(values = custom_colors) +  # Specify custom colors
    labs(title = "Stacked Bar Plot of subseted cells and filtered out cell after preprocessing",
         x = "dataset",
         y = "# cell",
         fill = "Variable") +
    theme_minimal()+
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
  

}

generate_plot_tissues <- function(df){
  total_counts = as.data.frame(table(df[["tissue"]]))
  colnames(total_counts) = c("tissue", "total")
  
   ggplot(df, aes(x = tissue, fill = ds_id)) +
    geom_bar(position = "stack") +
    coord_flip() +
    geom_text(
      data = subset(total_counts, total > 0),
      aes(x = tissue, y = 1000, label = total),
      position = position_identity(),
      hjust = 0,
      inherit.aes = FALSE,
      size = 3
    ) +
    labs(
      x = "Tissu",
      y = "Nombre d'occurrences",
      fill = "ds_id"
    ) +
    theme_minimal()
  
  
}

############ MAIN ####################


args <- commandArgs(trailingOnly = TRUE)

ds_id=args[1:(length(args)-3)] # get all data sets id passed from the shell command in snakemake
outputs=tail(args, n=3) 
output_plot_1 = outputs[1]
output_plot_2 = outputs[2]
output_md = outputs[3]
# output_plot=tail(args, n=1) # get the last argument passed from the shell command in snakemake

input_dir = "/home/lamothlu/projects/pancreas_deconv_data/results/20260206/01_preprocessing_output/"

# plot 

df <- concatenate_df(ds_id,input_dir)

png(output_plot_1)
generate_plot_filters(df)
dev.off()

# metadata

summary_list = list()
all_annot_tissue = data.frame()


for (ds in ds_id) {
  md = read.csv(paste0(input_dir,"01_",ds,"_metadata.csv"))
  md_00 = read.csv(paste0("/home/lamothlu/projects/pancreas_deconv_data/results/20260206/00_create_seurat_object_output/00_",ds,"_metadata.csv"))
  
  n_cells_00 = dim(md_00)[1]
  
  table = table(md$tissue)
  tissue_info <- paste(names(table),":", table, collapse = ", ")
  
  n_cells = dim(md)[1]
  
  n_reads = sum(md$nCount_RNA)
  
  mean_reads = round(n_reads/n_cells, digits = 0)
  
  nb_patients = length(levels(as.factor(md$patient)))
  if(nb_patients == 0) {nb_patients = "unknown"}
  
  if(is.na(md$published_annotation[1])) {
    published_annotation = "unknown"
    } else {published_annotation = "annotated"}
  
  # nb of sample per tissue type
    tissues = levels(as.factor(md$tissue))
    sample_per_tissue = ""
    for (i in 1:length(tissues)) {    
      nb_sample = length(levels(as.factor(md$sample[md$tissue == tissues[i]])))
      sample_per_tissue = paste(sample_per_tissue, tissues[i],":", nb_sample, collapse = ", ")
      }

  
    
  summary_list[[ds]] = c(n_cells_00 = n_cells_00,
                         n_cells = n_cells,
                         n_reads =sprintf("%.2e", as.numeric(n_reads)), # scientific notation
                         mean_reads = mean_reads,
                         published_annotation = published_annotation,
                         nb_patients = nb_patients,
                         tissue = tissue_info,
                         sample_per_tissue = sample_per_tissue
                         )

  
  all_annot_tissue = rbind(all_annot_tissue,data.frame(UMI = md$X,ds_id = md$ds_id, tissue = md$tissue))
  
  }

png(output_plot_2)
generate_plot_tissues(all_annot_tissue)
dev.off()

table = as.data.frame(t(as.data.frame(summary_list)))
write.csv(x = table, file = output_md)

