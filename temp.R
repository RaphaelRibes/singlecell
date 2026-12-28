## ----setup, include=FALSE-----------------------------------------------------
knitr::opts_chunk$set(echo = TRUE, warning = FALSE, message = FALSE)


## ----libraries----------------------------------------------------------------
library(dplyr)
library(Seurat)
library(future)
library(ggplot2)
library(patchwork)
library(clusterProfiler)
library(org.Hs.eg.db)

# Enable parallelization
plan("multisession", workers = 4)
options(future.globals.maxSize = 2000 * 1024^2)

# Set seed for reproducibility
set.seed(1234)


## ----load_data----------------------------------------------------------------
files <- c(
  "CAFs/CAFs/GSM4805570_CountsMatrix_20G00953M_TN.txt.gz",
  "CAFs/CAFs/GSM4805566_CountsMatrix_19G02977A_TN.txt.gz",
  "CAFs/CAFs/GSM4805568_CountsMatrix_19G02977B_TN.txt.gz"
)

# Read and combine data
counts_list <- lapply(files, function(f) {
  read.table(f, header = TRUE, row.names = 1, sep = "\t")
})

# Combine into one matrix
raw_counts <- do.call(cbind, counts_list)
dim(raw_counts)


## ----gene_mapping-------------------------------------------------------------
# Load annotations
annotations <- read.table("CAFs/ensembl-38-108-genes.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Standardize column names
colnames(annotations)[colnames(annotations) %in% c("gene_biotype", "Gene.type")] <- "type"
colnames(annotations)[colnames(annotations) %in% c("gene_id", "Gene.stable.ID")] <- "id"
colnames(annotations)[colnames(annotations) %in% c("gene_name", "Gene.name")] <- "name"

# Filter for protein coding genes
protein_coding <- annotations %>% filter(type == "protein_coding")

# Filter counts matrix
genes_to_keep <- intersect(rownames(raw_counts), protein_coding$id)
raw_counts_filtered <- raw_counts[genes_to_keep, ]

# Map Ensembl IDs to Symbols
id_to_symbol <- setNames(protein_coding$name, protein_coding$id)
gene_symbols <- id_to_symbol[rownames(raw_counts_filtered)]

# Handle missing symbols
ids <- rownames(raw_counts_filtered)
use_id <- is.na(gene_symbols) | gene_symbols == ""
gene_symbols[use_id] <- ids[use_id]

# Note: We aggregate duplicates because some Ensembl IDs map to the same Symbol.
# Summing counts ensures we don't lose expression data for that gene.
raw_counts_filtered <- rowsum(raw_counts_filtered, group = gene_symbols)

print(paste("Final dimensions:", paste(dim(raw_counts_filtered), collapse = " x ")))


## ----create_seurat------------------------------------------------------------
# Create Seurat Object (min.cells = 1%)
n_cells <- ncol(raw_counts_filtered)
seurat_obj <- CreateSeuratObject(counts = raw_counts_filtered, 
                                 project = "CAFs", 
                                 min.cells = 0.01 * n_cells, 
                                 min.features = 1000)

# Calculate Mitochondrial Percentage
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")

# QC Visualization
VlnPlot(seurat_obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)

# Filtering: Eliminate cells with >50,000 UMIs and >50% mitochondrial genes
seurat_obj <- subset(seurat_obj, subset = nCount_RNA < 50000 & percent.mt < 50)


## ----clustering PCA-----------------------------------------------------------
# Note: We use a loop here because the assignment strictly requires 3 clusters.
# In a real exploratory analysis, we might choose the resolution based purely on
# the granularity of the biology, but here we force k=3 to match the expected phenotypes.

seurat_obj <- NormalizeData(seurat_obj)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)
seurat_obj <- ScaleData(seurat_obj)
seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)

# Elbow Plot
ElbowPlot(seurat_obj)


## ----clustering the rest------------------------------------------------------
# Clustering
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:15)

found_res <- FALSE
res_range <- seq(from = 0.001, to = 0.15, by = 0.002)

for (res in res_range) {
  seurat_obj <- FindClusters(seurat_obj, resolution = res, verbose = FALSE)
  n_clust <- length(unique(Idents(seurat_obj)))
  
  if (n_clust == 3) {
    print(paste("Success: Found exactly 3 clusters at resolution", res))
    found_res <- TRUE
    break
  }
}

if (!found_res) {
  warning("Attention: Impossible de trouver exactement 3 clusters automatiquement.")
} else {
  seurat_obj <- RunTSNE(seurat_obj, dims = 1:15)
  DimPlot(seurat_obj, reduction = "tsne", label = TRUE, pt.size = 0.5) +
    ggtitle("Clustering with 3 Phenotypes (Targeted)")
}


## ----find_markers-------------------------------------------------------------
# Find markers for each cluster
markers <- FindAllMarkers(seurat_obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(n = 5, order_by = avg_log2FC)

knitr::kable(top_markers, caption = "Top 5 Markers per Cluster")


## ----go_enrichment------------------------------------------------------------
# GO Enrichment function
run_go <- function(cluster_id) {
  cluster_genes <- markers %>% filter(cluster == cluster_id) %>% pull(gene)
  gene_df <- bitr(cluster_genes, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  if (nrow(gene_df) > 0) {
    enrichGO(gene = gene_df$ENTREZID, OrgDb = org.Hs.eg.db, ont = "BP", readable = TRUE)
  } else { NULL }
}

# Run and plot for all clusters
for (i in levels(Idents(seurat_obj))) {
  ego <- run_go(i)
  if (!is.null(ego) && nrow(ego) > 0) {
    print(dotplot(ego, showCategory=10, title = paste("Cluster", i, "GO Enrichment")))
  }
}


## ----origin_prediction--------------------------------------------------------
# Signatures from the subject
signatures <- list(
  VSMC = c("PLN", "SORBS2", "PHLDA2", "SNCG", "MT1M", "MYH11"),
  HSC = c("FABP5", "HIGD1B", "AGT", "RGS5", "CPE", "SSTR2"),
  SAMes = c("LUM", "PTGDS", "DCN", "COL1A1", "FBLN1", "LTBP2")
)

# AddModuleScore calculates the average expression levels of each program (VSMC, HSC, SAMes)
# on a single-cell level, subtracted by the aggregated expression of control feature sets.
seurat_obj <- AddModuleScore(seurat_obj, features = signatures, name = "Origin_Score")

# Fix names (AddModuleScore appends numbers)
seurat_obj$VSMC_Score <- seurat_obj$Origin_Score1
seurat_obj$HSC_Score <- seurat_obj$Origin_Score2
seurat_obj$SAMes_Score <- seurat_obj$Origin_Score3

# Visualization of scores
VlnPlot(seurat_obj, features = c("VSMC_Score", "HSC_Score", "SAMes_Score"), group.by = "seurat_clusters", pt.size = 0)

# Automatic Identity Assignment
avg_scores <- seurat_obj@meta.data %>%
  group_by(seurat_clusters) %>%
  summarise(
    VSMC = mean(VSMC_Score),
    HSC = mean(HSC_Score),
    SAMes = mean(SAMes_Score)
  )

print(avg_scores)

# Assign name based on max score
new_ids <- apply(avg_scores[, -1], 1, function(x) names(x)[which.max(x)])
names(new_ids) <- avg_scores$seurat_clusters

# Rename clusters
seurat_obj <- RenameIdents(seurat_obj, new_ids)

# Final Plot
DimPlot(seurat_obj, reduction = "tsne", label = TRUE, pt.size = 0.5) + 
  ggtitle("Predicted Origin of CRC-LM CAF Subpopulations")


## ----marker_validation, fig.height=6, fig.width=10----------------------------
# 1. Define the specific markers from the PDF table
# We group them to make the plot easier to read
markers_list <- list(
  VSMC_Markers = c("PLN", "SORBS2", "PHLDA2", "SNCG", "MT1M", "MYH11"),
  HSC_Markers  = c("FABP5", "HIGD1B", "AGT", "RGS5", "CPE", "SSTR2"),
  SAMes_Markers = c("LUM", "PTGDS", "DCN", "COL1A1", "FBLN1", "LTBP2")
)

# Flatten the list for the DotPlot function
features_to_plot <- unlist(markers_list)

# 2. Filter out genes that might have been filtered out during QC
# (Safety check to prevent errors if a gene isn't in the matrix)
features_to_plot <- features_to_plot[features_to_plot %in% rownames(seurat_obj)]

# 3. Generate DotPlot
# REMOVED group.by = "ident". It defaults to the active clusters.
DotPlot(seurat_obj, features = features_to_plot) + 
  RotatedAxis() +
  ggtitle("Validation: Expression of Origin-Specific Markers") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  scale_color_gradient(low = "lightgrey", high = "blue")

