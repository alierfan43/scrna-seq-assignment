library(Seurat)
library(ggplot2)

dir.create("outputs/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week3", showWarnings = FALSE, recursive = TRUE)

seu_A <- readRDS("outputs/week3/week3_A_singler.rds")
seu_B <- readRDS("outputs/week3/week3_B_singler.rds")

# Task 7.2 diagnostics: SingleR labels & Sample dominance across clusters in A vs B
cat("\n=== Task 7.2: Top SingleR Labels Overall (Dataset B) ===\n")
print(head(sort(table(seu_B$SingleR_label), decreasing = TRUE), 12))

cat("\n=== Task 7.2: Sample x Cluster (Dataset A - Merged) ===\n")
tab_A <- table(Cluster = seu_A$louvain_clusters, Sample = seu_A$Sample)
print(tab_A)
write.csv(as.data.frame.matrix(tab_A), "outputs/week3/task7_2_sample_by_cluster_A.csv")

cat("\n=== Task 7.2: Sample x Cluster (Dataset B - Integrated) ===\n")
tab_B <- table(Cluster = seu_B$louvain_clusters, Sample = seu_B$Sample)
print(tab_B)
write.csv(as.data.frame.matrix(tab_B), "outputs/week3/task7_2_sample_by_cluster_B.csv")

cat("\n=== Task 7.2: Dominant SingleR Label per Cluster (Dataset B) ===\n")
dom_sr_B <- sapply(levels(seu_B$louvain_clusters), function(cl) {
  sub_lbl <- seu_B$SingleR_label[seu_B$louvain_clusters == cl]
  tt <- sort(table(sub_lbl), decreasing = TRUE)
  sprintf("%s (%.1f%%)", names(tt)[1], 100 * tt[1] / length(sub_lbl))
})
print(data.frame(Cluster = names(dom_sr_B), Dominant_SingleR = unname(dom_sr_B), stringsAsFactors = FALSE), row.names = FALSE)

# Continue with Dataset B and switch to RNA assay for gene expression analyses
chosen <- seu_B
DefaultAssay(chosen) <- "RNA"
Idents(chosen) <- chosen$louvain_clusters

dl <- tryCatch(GetAssayData(chosen, assay = "RNA", layer = "data"), error = function(e) GetAssayData(chosen, assay = "RNA", slot = "data"))
if (all(dl == 0)) {
  chosen <- NormalizeData(chosen, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Task 7.3.1: Marker genes of each cluster vs all other cells + Top 5 table
markers <- FindAllMarkers(
  chosen,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)
write.csv(markers, "outputs/week3/task7_3_all_markers_B.csv", row.names = FALSE)

top5 <- markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) |>
  dplyr::ungroup()
write.csv(top5, "outputs/week3/task7_3_top5_markers_B.csv", row.names = FALSE)

cat("\n=== Task 7.3.1: Top 5 Markers per Cluster (Dataset B, RNA assay) ===\n")
print(as.data.frame(top5[, c("cluster", "gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")]), row.names = FALSE)

# Task 7.3.2: DotPlot of Table 2 canonical markers across all clusters
t2_genes <- c(
  "CD3D", "CD3E", "IL7R", "CD4", "CD8A", "CD8B", "TRDC", "TRGC2",
  "GNLY", "NKG7", "KLRD1", "KLRF1",
  "MS4A1", "CD79A", "CD19", "IGJ", "MZB1", "XBP1",
  "CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "MS4A7", "LST1",
  "CD1C", "FCER1A", "CLEC10A", "LILRA4", "CLEC4C", "IL3RA",
  "FCGR3B", "CXCR2", "CSF3R", "PPBP", "PF4", "HBB", "HBA1", "HBA2",
  "MKI67", "TOP2A", "CD34"
)
present_t2 <- intersect(t2_genes, rownames(chosen))

p_dot <- DotPlot(chosen, features = present_t2) +
  RotatedAxis() +
  labs(title = "Task 7.3.2: Table 2 Markers Across Louvain Clusters (RNA)")
ggsave("plots/week3/task7_3_2_table2_dotplot.png", p_dot, width = 15, height = 6.5, dpi = 300)

# Task 7.3.4: Violin & UMAP plots for 3 top separating marker genes
sep_genes <- intersect(c("CD3D", "MS4A1", "LYZ", "GNLY", "PPBP"), rownames(chosen))[1:3]
if (length(sep_genes) == 3) {
  p_vln <- VlnPlot(chosen, features = sep_genes, pt.size = 0, ncol = 3)
  ggsave("plots/week3/task7_3_4_top3_markers_violin.png", p_vln, width = 13, height = 4.5, dpi = 300)

  p_fmap <- FeaturePlot(chosen, features = sep_genes, reduction = "umap", ncol = 3)
  ggsave("plots/week3/task7_3_4_top3_markers_umap.png", p_fmap, width = 13, height = 4.5, dpi = 300)
}

saveRDS(chosen, "outputs/week3/week3_B_markers_ready.rds")
cat("\nCompleted Task 7.2 diagnostics and Task 7.3 marker/plot generation.\n")
