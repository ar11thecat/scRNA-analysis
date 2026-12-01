```
          ▂▄▄  ▄  ▄   ▄                    ▂            ▄     
▂▄▄▄ ▂▄▄▂ █▔▀█ █▜▖█ ▗█▀▙    ▂▄▄▂ ▄▂▄▂ ▂▄▄▂ █  ▄  ▄ ▂▄▄▄ ▄ ▂▄▄▄
█▄▂  █▔ ▀ █▀▜▙ █ ▜█ █▘ █    ▀▂▄█ █▔ █ ▀▂▄█ █  █  █ █▄▂  █ █▄▂ 
 ▔▀█ █▂ ▂ █  █ █  █ █▀▀█    █▔▂█ █  █ █▔▂█ █  █ ▂█  ▔▀█ █  ▔▀█
▀▀▀▔ ▔▀▀▔ ▀  ▀ ▀  ▀ ▀  ▀    ▔▀▀▔ ▀  ▀ ▔▀▀▔ ▔▀ ▂▀▔█ ▀▀▀▔ ▀ ▀▀▀▔
                                              ▔▀▀▔            
```
<img width="1470" height="735" alt="melanoma scRNA analysis" src="https://github.com/user-attachments/assets/2dbbaf24-417c-451e-a330-780f8f317695" />

# Single-cell RNA-seq analysis of a human melanoma sample

A small practice project: quality control, clustering and cell type annotation of a 10x Genomics scRNA-seq dataset from a human melanoma tumor, using R and Seurat.

## Data

[Melanoma Tumor Derived Cells (v1.1)](https://www.10xgenomics.com/datasets/melanoma-tumor-derived-cells-v-1-1-2-standard-4-0-0), a public dataset from 10x Genomics (CC BY 4.0). It is **not included** in this repository. Download the *Feature / cell matrix (filtered)* archive from the
link above, extract it, and set the `data_dir` path at the top of `analysis.R`.

## Workflow

1. **Loading and filtering.** Genes detected in fewer than 10 cells and cells with fewer than 200 genes were dropped, with thresholds chosen from histograms.
2. **Cell QC**: removed cells with fewer than 2000 UMIs and more than 10% mitochondrial reads (a permissive cutoff, as tumor tissue is harder to dissociate), then removed doublets with `scDblFinder`.
3. **Normalisation and dimensionality reduction**: log-normalisation, 2000 variable genes, scaling, PCA, and UMAP on the first 20 PCs (chosen from the elbow plot).
4. **Clustering** with the Louvain algorithm, resolution 0.1 gave the most interpretable clusters (6 clusters).
5. **Annotation** using cluster marker genes (`FindAllMarkers`), hand-picked marker panels, melanoma gene programs from [Tirosh et al. 2016](https://doi.org/10.1126/science.aad0501), and `SingleR` with the Human Primary Cell Atlas as an automated cross-check.

## Results

| Cluster | Cell type | Key markers |
|---|---|---|
| 0, 3 | B cells | CD19, CD22, MS4A1, CD79A |
| 1 | CD8 T cells | CD3E, CD8A, CD7 |
| 2 | Myeloid (antigen-presenting) | LYZ, ITGAX, HLA-DRA |
| 4 | Plasmacytoid dendritic cells | IL3RA, LILRA4, CLEC4C |
| 5 | Melanoma | MIA, PMEL, MITF |

The tumor cells show a differentiated, MITF-high state with little CAF-like signal, following the Tirosh et al. programs.
