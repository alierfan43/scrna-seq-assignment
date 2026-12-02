library(Seurat)
library(ggplot2)

dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)

seu_int <- readRDS("outputs/week2/week2_integrated_clustered.rds")

# Set active identities to Louvain clusters and switch to RNA assay for marker testing
Idents(seu_int) <- seu_int$louvain_clusters
DefaultAssay(seu_int) <- "RNA"

# Normalize RNA assay if data layer is empty
data_layer <- tryCatch(
  GetAssayData(seu_int, assay = "RNA", layer = "data"),
  error = function(e) GetAssayData(seu_int, assay = "RNA", slot = "data")
)
if (all(data_layer == 0)) {
  seu_int <- NormalizeData(seu_int, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Find positive marker genes per cluster
markers <- FindAllMarkers(
  seu_int,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)

write.csv(markers, "outputs/week2/task7_all_markers.csv", row.names = FALSE)

top5_markers <- markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) |>
  dplyr::ungroup()

write.csv(top5_markers, "outputs/week2/task7_top5_markers_per_cluster.csv", row.names = FALSE)

cat("\n=== Top 3 Marker Genes per Cluster ===\n")
top3_markers <- markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 3, with_ties = FALSE) |>
  dplyr::ungroup()
print(as.data.frame(top3_markers[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]), row.names = FALSE)

# Canonical PBMC marker genes present in dataset
canonical_markers <- c("CD3D", "CD4", "CD8A", "MS4A1", "CD79A", "CD14", "LYZ", "FCGR3A", "GNLY", "NKG7", "PPBP", "IGLC2")
present_markers <- intersect(canonical_markers, rownames(seu_int))

if (length(present_markers) > 0) {
  p_dot <- DotPlot(seu_int, features = present_markers) +
    RotatedAxis() +
    labs(title = "Canonical PBMC Markers Across Louvain Clusters")
  ggsave("plots/week2/task7_pbmc_canonical_dotplot.png", p_dot, width = 11, height = 6, dpi = 300)
}

# Condition distribution across clusters (COVID vs Healthy)
cond_by_cluster <- prop.table(table(Cluster = seu_int$louvain_clusters, Condition = seu_int$Condition), margin = 1)
cond_df <- as.data.frame.matrix(round(100 * cond_by_cluster, 1))
cond_df$Cluster <- rownames(cond_df)
cond_df <- cond_df[, c("Cluster", setdiff(colnames(cond_df), "Cluster"))]
cat("\n=== Condition Percentage (%) per Cluster ===\n")
print(cond_df, row.names = FALSE)
write.csv(cond_df, "outputs/week2/task7_condition_by_cluster_pct.csv", row.names = FALSE)

saveRDS(seu_int, "outputs/week2/week2_annotated_ready.rds")
cat("\nCompleted marker discovery and cluster composition analysis successfully.\n")
