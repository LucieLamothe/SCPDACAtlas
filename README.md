# SCPDACAtlas 

We present a new workflow to robustly annotate single-cell RNA-seq data from Pancreatic ductal adenocarcinoma tissue. We introduce an annotation framework creating a consensus between 5 published single-cell RNA-seq annotation methods. 

<img src="./figure/abstract_fig_atlas_v11.png" alt="image">

> **Graphical abstract** 
1 - Single cell RNA-seq data are collected from public database and uniformly annotated. Markers were curated from the literature en reformatted into a coherent traceable extensive PDAC marker database. 2 - The selected cell labeling methods can be classified into three main categories. First, a gene set enrichment pseudobulk approach to assign labels to entire clusters. Then, another cluster level labeling approach where scores are calculated for individual cells, but cell type assignment is determined at the cluster level using two distinct methods.  Finally, methods that directly score and label cells individually. 3 - All single-cell datasets are available individually and as an integrated atlas,  with detailed and uniform metadata. Newly discovered specific markers for PDAC cell types are unveiled and publicly available.

<img src="./figure/Deconvpdac snakemake workflow diagram.drawio.png">

> **Workflow diagram**

**Abstract:** 

Pancreatic ductal adenocarcinoma (PDAC) is a highly aggressive and invasive tumoral lesion affecting the pancreas. Molecular analysis and classification based on gene expression landscapes is complicated by the intrinsic heterogeneity of PDAC tumors. Like all solid cancers, PDAC consist of a ‘tumor mass’ (predominantly epithelial cells) which is surrounded by a micro environment composed of stromal (fibroblasts, pericytes, endothelial) and immune cells, which provide support, nutrients and sometimes resistance or metastatic potential to neoplastic cells. Precise quantification of this tumor heterogeneity is of utmost importance, as these multiple components are key factors in explaining tumor progression and response to therapy.

A promising approach to accurately quantify cell type heterogeneity in PDAC relies on the recent emergence of bulk and spacial deconvolution algorithms based on single-cell reference profiles [1]. One of the main limitations of these approaches is the accuracy of the single-cell based profiles, which can strongly impair the quantification and the biological interpretation of the inferred tumor composition [2]. To overcome these difficulties, we built an integrative set of PDAC cell-type specific gene markers, based on a dedicated pre-established gene markers curation, and subsequent analysis and annotation of PDAC recent single-cell RNA-seq datasets within a consensus-driven framework. 
Using these finely annotated dataset we are running systemic identification of integrative new PDAC cell-types specific gene markers. We then intend to use these annotated dataset and associated newly uncovered markers to revise our current understanding of cell-type heterogeneity in PDAC, using single-cell based bulk deconvolution approaches and spacial transcriptomic analysis. 

References

[1] Francisco Avila Cobos et al. Genome Biology, 2023.

[2] Geng Chen et al. Frontiers in Genetics, 2019.

