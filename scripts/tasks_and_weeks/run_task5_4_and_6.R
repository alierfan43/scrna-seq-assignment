library(Seurat)
library(ggplot2)

dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)

w2_singlet_list <- readRDS("outputs/week2/week2_singlets_list.rds")
sample_ids <- names(w2_singlet_list)

for (sid in sample_ids) {
  seu <- w2_singlet_list[[sid]]
  if (length(VariableFeatures(seu)) == 0) {
    seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  }
  w2_singlet_list[[sid]] <- seu
}

# ------------------------------------------------------------------------------
# Task 5.4A: Merge Without Batch Correction
# ------------------------------------------------------------------------------
seu_merged <- merge(
  x = w2_singlet_list[[1]],
  y = w2_singlet_list[-1],
  add.cell.ids = sample_ids,
  project = "COVID_PBMC"
)
VariableFeatures(seu_merged) <- SelectIntegrationFeatures(object.list = w2_singlet_list, nfeatures = 2000)
seu_merged <- ScaleData(seu_merged, verbose = FALSE)
seu_merged <- RunPCA(seu_merged, npcs = 30, verbose = FALSE)
seu_merged <- RunUMAP(seu_merged, dims = 1:20, verbose = FALSE)

p_merge <- (
  DimPlot(seu_merged, reduction = "umap", group.by = "Sample") +
    labs(title = "Unintegrated Merge (20 PCs) - Sample")
) | (
  DimPlot(seu_merged, reduction = "umap", group.by = "Condition") +
    labs(title = "Unintegrated Merge (20 PCs) - Condition")
)
ggsave(
  "plots/week2/task5_4A_merge_umap_sample_condition.png",
  p_merge,
  width = 14,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------------------------
# Task 5.4B: Seurat Integration (Batch Correction)
# ------------------------------------------------------------------------------
anchors <- FindIntegrationAnchors(
  object.list = w2_singlet_list,
  anchor.features = 2000,
  dims = 1:20,
  verbose = FALSE
)
seu_int <- IntegrateData(anchorset = anchors, dims = 1:20, verbose = FALSE)

DefaultAssay(seu_int) <- "integrated"
seu_int <- ScaleData(seu_int, verbose = FALSE)
seu_int <- RunPCA(seu_int, npcs = 30, verbose = FALSE)
seu_int <- RunUMAP(seu_int, dims = 1:20, verbose = FALSE)

p_int <- (
  DimPlot(seu_int, reduction = "umap", group.by = "Sample") +
    labs(title = "Integrated Seurat (20 PCs) - Sample")
) | (
  DimPlot(seu_int, reduction = "umap", group.by = "Condition") +
    labs(title = "Integrated Seurat (20 PCs) - Condition")
)
ggsave(
  "plots/week2/task5_4B_integrated_umap_sample_condition.png",
  p_int,
  width = 14,
  height = 6,
  dpi = 300
)

# ------------------------------------------------------------------------------
# Task 6.1 & 6.2: PC Selection via ElbowPlot & Recomputed UMAP
# ------------------------------------------------------------------------------
p_elbow <- ElbowPlot(seu_int, ndims = 30) +
  labs(title = "PCA Elbow Plot - Integrated PBMC Singlets")
ggsave("plots/week2/task6_1_elbow_plot.png", p_elbow, width = 8, height = 5, dpi = 300)

n_pcs_use <- 15
seu_int <- RunUMAP(seu_int, dims = 1:n_pcs_use, verbose = FALSE)
seu_int <- FindNeighbors(seu_int, dims = 1:n_pcs_use, verbose = FALSE)

# ------------------------------------------------------------------------------
# Task 6.3: Louvain Clustering (Target: 7 - 15 clusters)
# ------------------------------------------------------------------------------
chosen_res <- 0.5
n_clusters_found <- NA

for (r in c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
  tmp <- FindClusters(seu_int, resolution = r, algorithm = 1, verbose = FALSE)
  k <- length(levels(Idents(tmp)))
  cat(sprintf("Louvain resolution %.1f -> %d clusters\n", r, k))
  if (k >= 7 && k <= 15 && is.na(n_clusters_found)) {
    chosen_res <- r
    n_clusters_found <- k
  }
}

if (is.na(n_clusters_found)) {
  tmp <- FindClusters(seu_int, resolution = chosen_res, algorithm = 1, verbose = FALSE)
  n_clusters_found <- length(levels(Idents(tmp)))
}

seu_int <- FindClusters(seu_int, resolution = chosen_res, algorithm = 1, verbose = FALSE)
seu_int$louvain_clusters <- Idents(seu_int)

p_louvain <- DimPlot(seu_int, reduction = "umap", group.by = "louvain_clusters", label = TRUE) +
  labs(title = sprintf("UMAP - Louvain (res = %.1f, k = %d)", chosen_res, n_clusters_found))
ggsave("plots/week2/task6_3_louvain_umap.png", p_louvain, width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# Task 6.4: Louvain vs Leiden Comparison
# ------------------------------------------------------------------------------
leiden_ok <- tryCatch({
  tmp_l <- FindClusters(seu_int, resolution = chosen_res, algorithm = 4, verbose = FALSE)
  seu_int$leiden_clusters <- Idents(tmp_l)
  TRUE
}, error = function(e) {
  cat("Note: Leiden unavailable in this setup:", conditionMessage(e), "\n")
  FALSE
})

if (leiden_ok) {
  cat("\n=== Louvain vs Leiden Table ===\n")
  print(table(Louvain = seu_int$louvain_clusters, Leiden = seu_int$leiden_clusters))
  p_leiden <- DimPlot(seu_int, reduction = "umap", group.by = "leiden_clusters", label = TRUE) +
    labs(title = sprintf("UMAP - Leiden (res = %.1f)", chosen_res))
  ggsave("plots/week2/task6_4_leiden_umap.png", p_leiden, width = 8, height = 6, dpi = 300)
}

# ------------------------------------------------------------------------------
# Task 6.5: Cluster Composition & QC Metrics
# ------------------------------------------------------------------------------
DefaultAssay(seu_int) <- "RNA"
cluster_qc_df <- do.call(rbind, lapply(levels(seu_int$louvain_clusters), function(cl) {
  idx <- which(seu_int$louvain_clusters == cl)
  sub_md <- seu_int@meta.data[idx, , drop = FALSE]
  sample_props <- sort(prop.table(table(sub_md$Sample)), decreasing = TRUE)
  data.frame(
    Cluster = cl,
    n_cells = length(idx),
    Top_Sample = names(sample_props)[1],
    Top_Sample_Pct = round(100 * as.numeric(sample_props[1]), 1),
    Median_Genes = round(median(sub_md$nFeature_RNA), 1),
    Median_UMIs = round(median(sub_md$nCount_RNA), 1),
    Median_MT_Pct = round(median(sub_md$percent.mt), 2),
    stringsAsFactors = FALSE
  )
}))

cat("\n=== Task 6.5: Cluster Composition & QC ===\n")
print(cluster_qc_df, row.names = FALSE)
write.csv(cluster_qc_df, "outputs/week2/task6_5_cluster_qc_summary.csv", row.names = FALSE)

saveRDS(seu_merged, "outputs/week2/week2_merged_unintegrated.rds")
saveRDS(seu_int, "outputs/week2/week2_integrated_clustered.rds")
cat("\nCompleted Task 5.4 and Task 6 successfully.\n")
