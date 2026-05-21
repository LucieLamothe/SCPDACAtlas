# DATASETS=["oh_k_2023","lin_w_2020"]
# DATASETS = ["lee_j_2021", "lin_w_2020"] #met
# DATASETS = ["peng_k_2019"]

DATASETS=[
"belle_j_2025-2", "lander_v_2023-1",
"chen_j_2023","lee_j_2021",
# "moncada_r_2020",
"peng_k_2019","schlesinger_y_2020", "werba_g_2023","baron_m_2016", "carpenter_e_2023","csy_m_2019", "kim_s_2024","lin_w_2020", "oh_k_2023", "schalck_a_2022", "steele_n_2020","wang_l_2023", "zhang_s_2023",
# "raghavan_s_2021",  "kemp_s_2021"
]

# DATASETS=[
# "belle_j_2025","chen_j_2023", "lee_j_2021", "moncada_r_2020", "peng_k_2019","schlesinger_y_2020", "werba_g_2023", "baron_m_2016", "carpenter_e_2023", "csy_m_2019", "kim_s_2024", "lander_v_2023","lin_w_2020", "oh_k_2023", "schalck_a_2022", "steele_n_2020", "wang_l_2023", "zhang_s_2023",
# # "raghavan_s_2021",  "kemp_s_2021"
# ]

# DATASETS=[
# "belle_j_2025-1","belle_j_2025-2", "lander_v_2023-1","lander_v_2023-2",
# "chen_j_2023", "lee_j_2021", "moncada_r_2020", "peng_k_2019","schlesinger_y_2020", "werba_g_2023", "baron_m_2016", "carpenter_e_2023", "csy_m_2019", "kim_s_2024", "lin_w_2020", "oh_k_2023", "schalck_a_2022", "steele_n_2020", "wang_l_2023", "zhang_s_2023",
#   # "raghavan_s_2021",  "kemp_s_2021"
#   ]

TISSUE_TAG = "pt_h_adj" # for file name definition step 02 & 03 & 04
TISSUE_LIST = "c('pt','h','adj')" # to pass as params of Rmd 
ANNOT_TO_POOL = "fine_consensus_annotation"

# this defines the annotation method name and associted step number in order for the consensus annotation to be agnostic of the method name. 

ANNOT_METHODS = ["02.1_fgsea","02.2_sctype","02.3_jasmine","02.4_scsorter","02.5_aucell"]

BASE_PATH = "/home/lamothlu/projects/pancreas_deconv_data/results/20260206"

rule all:
    input:
      expand(BASE_PATH + "/01_preprocessing_output/01_{ds}.rds", ds=DATASETS),
      expand(BASE_PATH +"/01_preprocessing_output/01.1_preprocessing_qc_plot.png"),
      expand(BASE_PATH +"/01_preprocessing_output/01.1_preprocessing_metadata.csv"),
      # ONLY 5 annotation methods allowed for consensus annotation, comment out if not used
      expand(BASE_PATH + "/02_cell_labelling_output/02.1_fgsea_annot_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      expand(BASE_PATH + "/02_cell_labelling_output/02.2_sctype_annot_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      expand(BASE_PATH + "/02_cell_labelling_output/02.3_jasmine_annot_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      expand(BASE_PATH + "/02_cell_labelling_output/02.4_scsorter_annot_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      expand(BASE_PATH + "/02_cell_labelling_output/02.5_aucell_annot_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      BASE_PATH + "/03_consensus_annotation_output/03_consensus_annotation_" + TISSUE_TAG + ".html",
      BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pool_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".html",
      expand(BASE_PATH + "/05.1_plot_per_ds_output/05.1_plot_per_ds_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".html", ds=DATASETS),
      BASE_PATH + "/06_harmony_int_output/06_harmony_int_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".html"





rule preprocessing:
    input:
        script="01_preprocessing.R",
        ds=BASE_PATH + "/00_create_seurat_object_output/00_{ds}.rds"
    output:
        output_seurat= BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        output_seurat_test= BASE_PATH + "/01_preprocessing_output/01_{ds}_test.rds",
        output_qc= BASE_PATH + "/01_preprocessing_output/01_{ds}_qc.rds",
        output_md= BASE_PATH + "/01_preprocessing_output/01_{ds}_metadata.csv"
    params:
        ds="{ds}"
    resources:
        threads=16,
        threads_fat = 5,
        walltime="48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript {input.script} {params.ds} {input.ds} {output.output_seurat} {output.output_seurat_test} {output.output_qc} {output.output_md}
        """


rule preprocessing_viz:
    input:
        script="01.1_preprocessing_viz.R",
        qc_df=expand( BASE_PATH + "/01_preprocessing_output/01_{ds}_qc.rds", ds=DATASETS),
        md_df=expand( BASE_PATH + "/01_preprocessing_output/01_{ds}_metadata.csv", ds=DATASETS)
    params:
        datasets=DATASETS # all the dataset are listed at once here not one by one for each job
    resources:
        threads=2,
        threads_fat = 1,
        walltime="48:00:00"
    output:
        output_plot_1= BASE_PATH + "/01_preprocessing_output/01.1_preprocessing_qc_plot.png",
        output_plot_2= BASE_PATH + "/01_preprocessing_output/01.1_preprocessing_tissue_plot.png",
        output_md =  BASE_PATH + "/01_preprocessing_output/01.1_preprocessing_metadata.csv"

    shell:
        """
        conda activate deconvpdac &&
        Rscript {input.script} {params.datasets} {output.output_plot_1} {output.output_plot_2} {output.output_md}
        """


rule fgsea_annot:
    input:
        script = "02.1_fgsea_annotation.Rmd",
        ds = BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        markerdb_file = BASE_PATH + "/marker_list/MarkerDB.csv"
    output:
        output_seurat = BASE_PATH + "/02_cell_labelling_output/02.1_fgsea_annot_{ds}_" + TISSUE_TAG + ".rds",
        output_md = BASE_PATH + "/02_cell_labelling_output/02.1_fgsea_annot_md_{ds}_" + TISSUE_TAG + ".csv",
        output_html = BASE_PATH + "/02_cell_labelling_output/02.1_fgsea_annot_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        tissue_list = TISSUE_LIST,
        base_path = BASE_PATH
    resources:
        threads=20,
        threads_fat = 6,
        mem_mb=500,
        walltime="48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}' , params = list(
            ds_id = '{params.ds}',
            input_ds = '{input.ds}',
            markerdb_file = '{input.markerdb_file}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_seurat = '{output.output_seurat}',
            output_md = '{output.output_md}',
            output_html = '{output.output_html}'
        ), output_file = '{output.output_html}' )"
        """

rule sctype_annot:
    input:
        script = "02.2_sctype_annotation.Rmd",
        ds = BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        markerdb_file = BASE_PATH + "/marker_list/MarkerDB.csv",
        markerdb_sctype_file = BASE_PATH + "/marker_list/reformated_MarkerDB_sctype.xlsx" #file generated with marker_list/refomat_gene_marker.R fom marker_list/MarkerDB.csv
    output:
        output_seurat = BASE_PATH + "/02_cell_labelling_output/02.2_sctype_annot_{ds}_" + TISSUE_TAG + ".rds",
        output_md = BASE_PATH + "/02_cell_labelling_output/02.2_sctype_annot_md_{ds}_" + TISSUE_TAG + ".csv",
        output_html = BASE_PATH + "/02_cell_labelling_output/02.2_sctype_annot_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        tissue_list = TISSUE_LIST,
        base_path = BASE_PATH
    resources:
        threads=20,
        threads_fat = 6,
        mem_mb=500,
        walltime="48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}' , params = list(
            ds_id = '{params.ds}',
            input_ds = '{input.ds}',
            markerdb_file = '{input.markerdb_file}',
            markerdb_sctype_file = '{input.markerdb_sctype_file}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_seurat = '{output.output_seurat}',
            output_md = '{output.output_md}',
            output_html = '{output.output_html}'
        ), output_file = '{output.output_html}' )"
        """

rule jasmine_annot:
    input:
        script = "02.3_jasmine_annotation.Rmd",
        ds = BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        markerdb_file = BASE_PATH + "/marker_list/MarkerDB.csv"
    output:
        output_seurat = BASE_PATH + "/02_cell_labelling_output/02.3_jasmine_annot_{ds}_" + TISSUE_TAG + ".rds",
        output_md = BASE_PATH + "/02_cell_labelling_output/02.3_jasmine_annot_md_{ds}_" + TISSUE_TAG + ".csv",
        output_html = BASE_PATH + "/02_cell_labelling_output/02.3_jasmine_annot_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        tissue_list = TISSUE_LIST,
        base_path = BASE_PATH
    resources:
        threads=20,
        threads_fat = 6,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}' , params = list(
            ds_id = '{params.ds}',
            input_ds = '{input.ds}',
            markerdb_file = '{input.markerdb_file}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_seurat = '{output.output_seurat}',
            output_md = '{output.output_md}',
            output_html = '{output.output_html}'
        ), output_file = '{output.output_html}' )"
        """

rule scsorter_annot:
    input:
        script = "02.4_scsorter_annotation.Rmd",
        ds = BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        markerdb_file = BASE_PATH + "/marker_list/MarkerDB.csv"
    output:
        output_seurat = BASE_PATH + "/02_cell_labelling_output/02.4_scsorter_annot_{ds}_" + TISSUE_TAG + ".rds",
        output_md = BASE_PATH + "/02_cell_labelling_output/02.4_scsorter_annot_md_{ds}_" + TISSUE_TAG + ".csv",
        output_html = BASE_PATH + "/02_cell_labelling_output/02.4_scsorter_annot_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        tissue_list = TISSUE_LIST,
        base_path = BASE_PATH
    resources:
        threads=20,
        threads_fat = 6,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}' , params = list(
            ds_id = '{params.ds}',
            input_ds = '{input.ds}',
            markerdb_file = '{input.markerdb_file}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_seurat = '{output.output_seurat}',
            output_md = '{output.output_md}',
            output_html = '{output.output_html}'
        ), output_file = '{output.output_html}' )"
        """

rule aucell_annot:
    input:
        script = "02.5_aucell_annotation.Rmd",
        ds = BASE_PATH + "/01_preprocessing_output/01_{ds}.rds",
        markerdb_file = BASE_PATH + "/marker_list/MarkerDB.csv"
    output:
        output_seurat = BASE_PATH + "/02_cell_labelling_output/02.5_aucell_annot_{ds}_" + TISSUE_TAG + ".rds",
        output_md = BASE_PATH + "/02_cell_labelling_output/02.5_aucell_annot_md_{ds}_" + TISSUE_TAG + ".csv",
        output_html = BASE_PATH + "/02_cell_labelling_output/02.5_aucell_annot_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        tissue_list = TISSUE_LIST,
        base_path = BASE_PATH
    resources:
        threads=20,
        threads_fat = 6,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}' , params = list(
            ds_id = '{params.ds}',
            input_ds = '{input.ds}',
            markerdb_file = '{input.markerdb_file}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_seurat = '{output.output_seurat}',
            output_md = '{output.output_md}',
            output_html = '{output.output_html}'
        ), output_file = '{output.output_html}' )"
        """

# all the input file woumd be too long to intput as params in a Rscript command, this intermediary rule writes a json file that will be used as intput with all metadata path of all emthod for DATASETS.         
rule write_consensus_params:
    input:
        **{
            "method_" + str(i+1): expand(
                BASE_PATH + "/02_cell_labelling_output/" + method + "_annot_md_{ds}_" + TISSUE_TAG + ".csv",
                ds=DATASETS
            )
            for i, method in enumerate(ANNOT_METHODS)
        }
    output:
        params_json = BASE_PATH + "/03_consensus_annotation_output/03_consensus_params.json"
    resources:
        threads=1,
        threads_fat = 1,
        mem_mb = 1000,
        walltime = "48:00:00"
    run:
        import json
        params_dict = {
            "method_1_files": list(input.method_1),
            "method_2_files": list(input.method_2),
            "method_3_files": list(input.method_3),
            "method_4_files": list(input.method_4),
            "method_5_files": list(input.method_5),
        }
        with open(output.params_json, "w") as f:
            json.dump(params_dict, f)

rule consensus_annotation:
    input:
        script = "03_consensus_annotation.Rmd",
        params_json = BASE_PATH + "/03_consensus_annotation_output/03_consensus_params.json"
    output:
        output_html = BASE_PATH + "/03_consensus_annotation_output/03_consensus_annotation_" + TISSUE_TAG + ".html",
        consensus_md = expand(
            BASE_PATH + "/03_consensus_annotation_output/03_consensus_annot_md_{ds}_" + TISSUE_TAG + ".csv",
            ds=DATASETS
        )
    params:
        tissue_list = TISSUE_LIST,
        output_dir = BASE_PATH + "/03_consensus_annotation_output",
        base_path = BASE_PATH,
        cell_type_hierarchy = BASE_PATH + "/supp/cell_type_hierarchy.csv"
    resources:
        threads=5,
        threads_fat = 1,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}', params = list(
            params_json = '{input.params_json}',
            tissue_list = {params.tissue_list},
            base_path = '{params.base_path}',
            output_dir = '{params.output_dir}',
            cell_type_hierarchy = '{params.cell_type_hierarchy}'
        ), output_file = '{output.output_html}')"
        """


        
# all the input file woumd be too long to intput as params in a Rscript command, this intermediary rule writes a json file that will be used as intput. 
rule write_pool_params:
    input:
        consensus_md = expand(BASE_PATH + "/03_consensus_annotation_output" + "/03_consensus_annot_md_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS),
        seurat_rds = expand(BASE_PATH + "/02_cell_labelling_output/" + ANNOT_METHODS[0] + "_annot_{ds}_" + TISSUE_TAG + ".rds", ds=DATASETS)
    output:
        params_json = BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pool_params.json"
    params: 
        reduced_ds_output = expand(BASE_PATH + "/04_reduce_and_pool_output/04_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".rds", ds=DATASETS),
        counts_output =  expand(BASE_PATH + "/04_reduce_and_pool_output/04_counts_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS),
        md_output = expand(BASE_PATH + "/04_reduce_and_pool_output/04_md_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS)
    resources:
        threads=1,
        threads_fat = 1,
        mem_mb = 1000,
        walltime = "48:00:00"
    run:
        import json
        params_dict = {
            "consensus_md_files": list(input.consensus_md),
            "seurat_rds_files": list(input.seurat_rds),
            "reduced_ds_output": list(params.reduced_ds_output),
            "counts_output": list(params.counts_output),
            "md_output": list(params.md_output)
        }
        with open(output.params_json, "w") as f:
            json.dump(params_dict, f)


rule pool:
    input:
        script = "04_reduce_and_pool.Rmd",
        params_json = BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pool_params.json",
        consensus_md = expand(BASE_PATH + "/03_consensus_annotation_output" + "/03_consensus_annot_md_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS),
        seurat_rds = expand(BASE_PATH + "/02_cell_labelling_output/" + ANNOT_METHODS[0] + "_annot_{ds}_" + TISSUE_TAG + ".rds", ds=DATASETS)
    output:
        output_html = BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pool_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".html",
        reduced_pooled_ds_output = BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pooled_ds_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".rds",
        reduced_ds_output = expand(BASE_PATH + "/04_reduce_and_pool_output/04_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".rds", ds=DATASETS),
        counts_output =  expand(BASE_PATH + "/04_reduce_and_pool_output/04_counts_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS),
        md_output = expand(BASE_PATH + "/04_reduce_and_pool_output/04_md_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".csv", ds=DATASETS)
    params:
        tissue_list = TISSUE_LIST,
        md_to_pool = ANNOT_TO_POOL,
        base_path = BASE_PATH,
        output_dir = BASE_PATH + "/04_reduce_and_pool_output",
    resources:
        threads=30,
        threads_fat = 3,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}', params = list(
            params_json = '{input.params_json}',
            md_to_pool = '{params.md_to_pool}',
            tissue_list = {params.tissue_list},
            output_dir = '{params.output_dir}',
            reduced_pooled_ds_output = '{output.reduced_pooled_ds_output}',
            base_path = '{params.base_path}'
        ), output_file = '{output.output_html}')"
        """


rule plot_per_ds:
    input:
        script = "05.1_plot_per_ds.Rmd",
        ds = BASE_PATH + "/04_reduce_and_pool_output/04_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".rds"
    output:
        output_html = BASE_PATH + "/05.1_plot_per_ds_output/05.1_plot_per_ds_" + ANNOT_TO_POOL + "_{ds}_" + TISSUE_TAG + ".html"
    params:
        ds = "{ds}",
        output_dir = BASE_PATH + "/05.1_plot_per_ds_output/",
        md_to_pool = ANNOT_TO_POOL,
        violin_plot_markers_file = BASE_PATH + "/supp/violin_plot_markers.csv",
        base_path = BASE_PATH
    resources:
        threads=5,
        threads_fat = 1,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}', params = list(
            ds_file = '{input.ds}',
            ds_id = '{params.ds}',
            md_to_pool = '{params.md_to_pool}',
            violin_plot_markers_file = '{params.violin_plot_markers_file}',
            base_path = '{params.base_path}'
        ), output_file = '{output.output_html}')"
        """


rule harmony_int:
    input:
        script = "06_harmony_int.Rmd",
        pool = BASE_PATH + "/04_reduce_and_pool_output/04_reduce_and_pooled_ds_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".rds"
    output:
        output_dir = directory(BASE_PATH + "/06_harmony_int_output_" + TISSUE_TAG ),
        output_html = BASE_PATH + "/06_harmony_int_output/06_harmony_int_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".html",
        output_rds = BASE_PATH + "/06_harmony_int_output/06_harmony_int_" + ANNOT_TO_POOL + "_" + TISSUE_TAG + ".rds"
    params:
        md_to_pool = ANNOT_TO_POOL
        
    resources:
        threads=20,
        threads_fat = 10,
        mem_mb = 1000,
        walltime = "48:00:00"
    shell:
        """
        conda activate deconvpdac &&
        Rscript -e "rmarkdown::render('{input.script}', params = list(
            pool = '{input.pool}',
            md_to_pool = '{params.md_to_pool}',
            output_rds = '{output.output_rds}'
        ), output_file = '{output.output_html}')"
        """
