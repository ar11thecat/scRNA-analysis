# ---- DATA LOADING ----

library(Seurat)

counts <- Read10X(data.dir = "./sc5p_v1p1_hs_melanoma_10k_filtered_feature_bc_matrix/filtered_feature_bc_matrix")
feature_counts <- rowSums(counts > 0) # non-zero cells for each feature
cell_counts <- colSums(counts > 0) # non-zero features for each cell

hist(log10(feature_counts), breaks = 100) # filter out features with too little cells
hist(cell_counts[cell_counts < 1000], breaks = 100) # filter out cells with low counts

melanoma <- CreateSeuratObject(counts = counts, project = "melanoma10k",
                                min.cells = 10, min.features = 200) # parameters picked from the histograms


# ---- DATA CLEANING ----
library(scDblFinder)

# find cells with low counts
hist(melanoma$nCount_RNA[melanoma$nCount_RNA < 10000], breaks = 100)
melanoma <- subset(melanoma, subset = nCount_RNA > 2000) # parameter picked from the histogram

# find cells with high mitochondrial gene counts
grep("^MT-", rownames(melanoma), value = TRUE)
melanoma$mitoc.pc <- PercentageFeatureSet(melanoma, pattern = "^MT-")
hist(melanoma$mitoc.pc[melanoma$mitoc.pc > 5], breaks = 100)
melanoma <- subset(melanoma, subset = mitoc.pc < 10) # arbitrary parameter

# find likely doublets
doublets <- scDblFinder(LayerData(melanoma, layer = "counts"))
melanoma$scDblFinder.class <- doublets$scDblFinder.class
VlnPlot(melanoma, features = c("nCount_RNA", "nFeature_RNA"), group.by = "scDblFinder.class",
        pt.size = 0, log = TRUE)
melanoma <- subset(melanoma, subset = scDblFinder.class == "singlet")


# ---- QUALITY CONTROL ----

# Normalise and find variable features: the PCA will be calculated on these
melanoma <- NormalizeData(melanoma, normalization.method = "LogNormalize",
                          scale.factor = 10000) # standard parameter
melanoma <- FindVariableFeatures(melanoma, selection.method = "vst",
                                 nfeatures = 2000) # standard parameter

# Scale
melanoma <- ScaleData(melanoma)

# PCA
melanoma <- RunPCA(melanoma)

FeaturePlot(melanoma, reduction = "pca", features = "nCount_RNA")
FeaturePlot(melanoma, reduction = "pca", features = "mitoc.pc")
# try this before and after eliminating doublets, and see if doublet cluster together
DimPlot(melanoma, reduction = "pca", group.by = "scDblFinder.class")

# UMAP
ElbowPlot(melanoma, ndims = 50)
melanoma <- RunUMAP(melanoma, dims = 1:20, seed.use = 13) # dims indicates which PCs to use, picked from the elbow plot

FeaturePlot(melanoma, reduction = "umap", features = "nCount_RNA", max.cutoff = "q95")
FeaturePlot(melanoma, reduction = "umap", features = "mitoc.pc")

# what to look for in pca and umap: whether there are components or clusters that obviously
# correlate with QC parameters, such as low counts, high mitoc percent etc.
# if there is a correlation (eg. a cluster with high counts) think if there could be a
# biological explanation, or if it must be an artifact


# ---- CLUSTERING ----

melanoma <- FindNeighbors(melanoma, dims = 1:20) # dims indicates which PCs to use, picked from the elbow plot
melanoma <- FindClusters(melanoma, resolution = c(0.1, 0.2, 0.5), algorithm = 1)
# tried different resolutions, these look best
# tried with Leiden (algorithm = 4) and it looks identical

DimPlot(melanoma, reduction = "umap", group.by = "RNA_snn_res.0.1")
DimPlot(melanoma, reduction = "umap", group.by = "RNA_snn_res.0.2")
DimPlot(melanoma, reduction = "umap", group.by = "RNA_snn_res.0.5")
melanoma$seurat_clusters <- melanoma$RNA_snn_res.0.1 # this looks best
Idents(melanoma) <- melanoma$seurat_clusters


# ---- ANNOTATION ----
library(dplyr)
library(SingleR)
library(celldex)

# Find the characteristic markers of each cluster
cluster_markers <- FindAllMarkers(melanoma, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 1)
cluster_markers <- cluster_markers %>%
    filter(p_val_adj < 0.05) %>%
    group_by(cluster) %>%
    sort_by(sign(cluster_markers$avg_log2FC)*cluster_markers$p_val) %>%
    slice_head(n = 100)

# Print the 10 most relevant markers of each cluster
markers.table <- as.data.frame(split(cluster_markers$gene, cluster_markers$cluster))
colnames(markers.table) <- c("cluster.0", "cluster.1", "cluster.2", "cluster.3", "cluster.4", "cluster.5")
head(markers.table, 10)

# Find the characteristic markers of the melanoma-suspect cluster
mel_markers <- FindMarkers(melanoma, ident.1 = 5, min.ptc = 0.25, logfc.threshold = 1)
mel_markers <- mel_markers[mel_markers$p_val_adj < 0.05, ]
head(mel_markers, 10)

# Manual annotation with custom panels
general_panel <- c("CD19","CD22", # B
                   "CD3E", "CD7", "CD4", "CD8A", # T
                   "HLA-DRA", # generic APC
                   "LYZ", "ITGAX", # monocyte (lysozyme, CD11c)
                   "IL3RA", # plasmacytoid DC (CD123)
                   "MIA","PMEL") # melanoma
# cytotoxic_panel <- c("GZMB","PRF1", "NKG7")
# pdc_panel <- c("CD4", "LILRA4", "IL3RA", "CLEC4C", "TLR7", "TLR9")
FeaturePlot(melanoma, reduction = "umap", features = general_panel) & NoLegend() & NoAxes()
VlnPlot(melanoma, features = general_panel)

# panels based on the paper "Dissecting the multicellular ecosystem of metastatic melanoma by single-cell RNA-seq" by Tirosh et al.
mel_panel <- c("MITF", "TYR", "PMEL", "MLANA", "AXL", "NGFR")
caf_panel <- c("CXCL12", "CCL19", "PDL2", "C1S", "C1R", "C3", "CFB", "SERPING1")

mel_panel %in% rownames(mel_markers)
VlnPlot(melanoma, features = mel_panel) # shows MITF-high orientation (differentiated cells)
VlnPlot(melanoma, features = caf_panel) # shows little CAF activity, consistent with MITF-high orientation

# Automatic annotation with SingleR
ref_cells <- SingleR::HumanPrimaryCellAtlasData()
cluster_ann <- SingleR(test = LayerData(melanoma, layer = "data"), ref = ref_cells,
                       labels = ref_cells$label.main, clusters = melanoma$seurat_clusters)
cluster_ann


# ---- CONCLUSION ----

# Final annotation 
cluster_labels <- c("0" = "B lymphocyte", "1" = "CD8 T lymphocyte", "2" = "Myeloid (APC)",
                    "3" = "B lymphocyte", "4" = "Plasmacytoid dendritic cell", "5" = "Melanoma")
melanoma$celltype <- unname(cluster_labels[as.character(melanoma$seurat_clusters)])
DimPlot(melanoma, reduction = "umap", group.by = "celltype", label = TRUE, repel = TRUE)


