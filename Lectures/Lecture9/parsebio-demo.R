if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

if (!requireNamespace("Nebulosa", quietly = TRUE))
    BiocManager::install("Nebulosa")

if (!requireNamespace("Seurat", quietly = TRUE))
    BiocManager::install("Seurat")
    # install.packages("Seurat")

if (!requireNamespace("dplyr", quietly = TRUE))
    BiocManager::install("dplyr")

if (!requireNamespace("viridisLite", quietly = TRUE))
    BiocManager::install("viridisLite")

if (!requireNamespace("openxlsx", quietly = TRUE))
    BiocManager::install("openxlsx")

if (!requireNamespace("HGNChelper", quietly = TRUE))
    BiocManager::install("HGNChelper")

library(dplyr)
library(Seurat)
library(patchwork)
library(Nebulosa)
library(viridisLite)
library(openxlsx)
library(HGNChelper)

lapply(c("dplyr","Seurat","HGNChelper","openxlsx"), library, character.only = T)

# Company's ReadParseBio program is given a directory and collects a bunch of its
# "intermediate output" files and can create a gene expression matrix from them.
pbmc.data <- ReadParseBio(data.dir = "./data"

# Create Seurat object
pbmc <- CreateSeuratObject(counts = pbmc.data, project = "pbmcParse", min.cells = 3, min.features = 200)

# Print out and look at cell names, counts for a particular gene
head(pbmc)

# Print object itself. See we have 27,091 genes across 10,134 cells
pbmc
pbmc[[]]
pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")
pbmc[[]]

# Shows a couple of quality control plots (like mitochondrial content)
VlnPlot(pbmc, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

plot1 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(pbmc, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

# Subset to higher quality and then log-transform:
pbmc <- subset(pbmc, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 5)
pbmc <- NormalizeData(pbmc)

# Find variable genes in the dataset:
pbmc <- FindVariableFeatures(pbmc, selection = "vst", nfeatures = 2000)

# Get the top 10 most variable genes:
top10 <- head(VariableFeatures(pbmc),10)
top10

# plot feaures of the variable genes w/o labels:
plot1 <- VariableFeaturePlot(pbmc)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot1 + plot2

# 
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))

# Examine and visualize PCA results a few different ways
print(pbmc[["pca"]], dims = 1:5, nFeatures = 5)

VizDimLoadings(pbmc, dims = 1:2, reduction = "pca")
DimPlot(pbmc, reduction = "pca") + NoLegend()
ElbowPlot(pbmc)

# Compute nearest neighbors graph for use with UMAP
pbmc <- FindNeighbors(pbmc, dims = 1:10)

pbmc <- FindClusters(pbmc, resolution = 0.5)

# Show UMap. This is what we did for Assign 3 basically.
pbmc <- RunUMAP(pbmc, dims = 1:10)
DimPlot(pbmc, reduction = "umap")
# Gene plot for CD20 (or MS4A1)
FeaturePlot(object = pbmc, features = 'MS4A1')
FeaturePlot(object = pbmc, features = 'ITGAM', order=TRUE, pt.size=1)

# What cell is what? import a new library.
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/gene_sets_prepare.R")
source("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/R/sctype_score_.R")

gs_list = gene_sets_prepare("https://raw.githubusercontent.com/IanevskiAleksandr/sc-type/master/ScTypeDB_short.xlsx", "Immune system")

es.max = sctype_score(scRNAseqData = pbmc[["RNA"]]$scale.data, scaled = TRUE, gs = gs_list$gs_positive, gs2 = gs_list$gs_negative)

cl_results = do.call("rbind", lapply(unique(pbmc@meta.data$seurat_clusters), function(cl){
                                es.max.cl = sort(rowSums(es.max[ ,rownames(pbmc@meta.data[pbmc@meta.data$seurat_clusters==cl,
                                            ])]), decreasing = !0)
                                head(data.frame(cluster = cl, type = names(es.max.cl), scores = es.max.cl,
                                                ncells = sum(pbmc@meta.data$seurat_clusters==cl)), 10)
                                }))

sctype_scores = cl_results %>% group_by(cluster) %>% top_n(n = 1, wt = scores)

sctype_scores$type[as.numeric(as.character(sctype_scores$scores)) < sctype_scores$ncells/4] = "Unknown"

print(sctype_scores[,1:3])

pbmc@meta.data$customclassif = ""

for(j in unique(sctype_scores$cluster)){
	cl_type = sctype_scores[sctype_scores$cluster==j,];
	pbmc@meta.data$customcassif[pbmc@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])}
	
umap_coords <- Embeddings(pbmc, reduction = "umap")

pbmc@meta.data$customclassif = ""
for(j in unique(sctype_scores$cluster)){
  cl_type = sctype_scores[sctype_scores$cluster==j,];
  pbmc@meta.data$customclassif[pbmc@meta.data$seurat_clusters == j] = as.character(cl_type$type[1])
}

meta <- pbmc@meta.data

DimPlot(pbmc, reduction = "umap", label=TRUE, group.by = "customclassif")


write.csv(umap_coords, file = "./umap_coords.csv")
write.csv(meta, file = "./parse_meta.csv")

rna_counts <- pbmc[["RNA"]]$data
write.table(rna_counts, file = "./rna_counts.tsv", sep = "\t", quote = FALSE)



