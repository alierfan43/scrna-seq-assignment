library(Seurat)
library(ggplot2)
library(monocle3)
library(SeuratWrappers)

dir.create("outputs/week4", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week4", showWarnings = FALSE, recursive = TRUE)

seu <- readRDS("outputs/week3/week3_annotated_final.rds")
DefaultAssay(seu) <- "RNA"

get_root_node <- function(cds_obj, cell_mask) {
  pr_graph_aux <- principal_graph_aux(cds_obj)[["UMAP"]]
  pr_graph <- principal_graph(cds_obj)[["UMAP"]]
  closest_vertex <- pr_graph_aux$pr_graph_cell_proj_closest_vertex
  closest_vertex <- as.matrix(closest_vertex[colnames(cds_obj), ])
  cells_in_group <- colnames(cds_obj)[cell_mask]
  if (length(cells_in_group) == 0) return(igraph::V(pr_graph)$name[1])
  root_pr_nodes <- igraph::V(pr_graph)[closest_vertex[cells_in_group, ]]$name
  root_pr_nodes <- root_pr_nodes[!is.na(root_pr_nodes)]
  if (length(root_pr_nodes) == 0) return(igraph::V(pr_graph)$name[1])
  names(sort(table(root_pr_nodes), decreasing = TRUE))[1]
}

# ==============================================================================
# Task 10.2: B cells -> Plasmablasts
# ==============================================================================
b_pb <- subset(seu, subset = cell_type %in% c("B", "PB"))
b_pb <- NormalizeData(b_pb, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
b_pb <- FindVariableFeatures(b_pb, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
b_pb <- ScaleData(b_pb, verbose = FALSE)
b_pb <- RunPCA(b_pb, npcs = 20, verbose = FALSE)
b_pb <- RunUMAP(b_pb, dims = 1:15, verbose = FALSE)
b_pb <- FindNeighbors(b_pb, dims = 1:15, verbose = FALSE)
b_pb <- FindClusters(b_pb, resolution = 0.3, verbose = FALSE)
b_pb$b_subcluster <- Idents(b_pb)

b_markers <- FindAllMarkers(b_pb, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(b_markers, "outputs/week4/task10_2_b_pb_subcluster_markers.csv", row.names = FALSE)

b_top3 <- b_markers |>
  dplyr::group_by(cluster) |>
  dplyr::slice_max(order_by = avg_log2FC, n = 3, with_ties = FALSE) |>
  dplyr::ungroup()
cat("\n=== Task 10.2.1: Top 3 Markers per B/PB Sub-cluster (res=0.3) ===\n")
print(as.data.frame(b_top3[, c("cluster", "gene", "avg_log2FC")]), row.names = FALSE)

p_b_sub <- DimPlot(b_pb, reduction = "umap", group.by = "b_subcluster", label = TRUE) +
  labs(title = "Task 10.2.1: B & Plasmablast Sub-clusters (res=0.3)")
ggsave("plots/week4/task10_2_1_b_pb_subclusters.png", p_b_sub, width = 8, height = 6, dpi = 300)

cds_b <- as.cell_data_set(b_pb)
rowData(cds_b)$gene_short_name <- rownames(cds_b)
cds_b <- cluster_cells(cds_b, reduction_method = "UMAP")
cds_b <- learn_graph(cds_b, use_partition = FALSE)

# Root in B cells (non-PB)
root_b <- get_root_node(cds_b, colData(cds_b)$cell_type == "B")
cds_b <- order_cells(cds_b, root_pr_nodes = root_b)

p_b_traj_sub <- plot_cells(cds_b, color_cells_by = "b_subcluster", label_groups_by_cluster = FALSE) +
  labs(title = "Task 10.2.2: B/PB Trajectory by Sub-cluster")
p_b_traj_pt <- plot_cells(cds_b, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE) +
  labs(title = "Task 10.2.2: B/PB Trajectory by Pseudotime")
ggsave("plots/week4/task10_2_2_b_pb_trajectory_subcluster.png", p_b_traj_sub, width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_2_2_b_pb_trajectory_pseudotime.png", p_b_traj_pt, width = 8, height = 6, dpi = 300)

b_pt_genes <- intersect(c("TCL1A", "MS4A1", "MKI67", "PRDM1", "XBP1", "MZB1"), rownames(cds_b))
if (length(b_pt_genes) > 0) {
  p_b_genes <- plot_genes_in_pseudotime(cds_b[b_pt_genes, ], color_cells_by = "b_subcluster", ncol = 2)
  ggsave("plots/week4/task10_2_3_b_pb_genes_pseudotime.png", p_b_genes, width = 9, height = 8, dpi = 300)
}
saveRDS(cds_b, "outputs/week4/week4_cds_b_pb.rds")

# ==============================================================================
# Task 10.3: Monocytes trajectory (root in CD14 -> reversed to non-classical end)
# ==============================================================================
mono <- subset(seu, subset = cell_type == "CD14")
mono <- NormalizeData(mono, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
mono <- FindVariableFeatures(mono, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
mono <- ScaleData(mono, verbose = FALSE)
mono <- RunPCA(mono, npcs = 20, verbose = FALSE)
mono <- RunUMAP(mono, dims = 1:15, verbose = FALSE)
mono <- FindNeighbors(mono, dims = 1:15, verbose = FALSE)
mono <- FindClusters(mono, resolution = 0.3, verbose = FALSE)
mono$mono_subcluster <- Idents(mono)

mono_markers <- FindAllMarkers(mono, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(mono_markers, "outputs/week4/task10_3_1_mono_subcluster_markers.csv", row.names = FALSE)

cat("\n=== Task 10.3.2: Monocyte Sub-cluster x Sample Counts ===\n")
tab_mono_sample <- table(SubCluster = mono$mono_subcluster, Sample = mono$Sample)
print(tab_mono_sample)
write.csv(as.data.frame.matrix(tab_mono_sample), "outputs/week4/task10_3_2_mono_subcluster_by_sample.csv")

cds_m <- as.cell_data_set(mono)
rowData(cds_m)$gene_short_name <- rownames(cds_m)
cds_m <- cluster_cells(cds_m, reduction_method = "UMAP")
cds_m <- learn_graph(cds_m, use_partition = FALSE)

# Root in classical CD14-high cells (top quartile of S100A8/VCAN)
s100_idx <- which(rownames(cds_m) == "S100A8")
if (length(s100_idx) == 1) {
  expr_s100 <- as.numeric(logcounts(cds_m)[s100_idx, ])
  root_mask <- expr_s100 >= quantile(expr_s100, 0.75, na.rm = TRUE)
  alt_mask  <- expr_s100 <= quantile(expr_s100, 0.25, na.rm = TRUE)
} else {
  root_mask <- rep(TRUE, ncol(cds_m))
  alt_mask  <- rep(FALSE, ncol(cds_m))
}

root_m1 <- get_root_node(cds_m, root_mask)
cds_m1 <- order_cells(cds_m, root_pr_nodes = root_m1)

p_m_sub <- plot_cells(cds_m1, color_cells_by = "mono_subcluster", label_groups_by_cluster = FALSE) +
  labs(title = "Task 10.3.2: Monocyte Trajectory by Sub-cluster")
p_m_pt  <- plot_cells(cds_m1, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE) +
  labs(title = "Task 10.3.2: Monocyte Trajectory by Pseudotime")
p_m_smp <- plot_cells(cds_m1, color_cells_by = "Sample", label_groups_by_cluster = FALSE) +
  labs(title = "Task 10.3.2: Monocyte Trajectory by Sample")
ggsave("plots/week4/task10_3_2_mono_traj_subcluster.png", p_m_sub, width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_3_2_mono_traj_pseudotime.png", p_m_pt, width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_3_2_mono_traj_sample.png", p_m_smp, width = 8, height = 6, dpi = 300)

m_pt_genes <- intersect(c("S100A8", "VCAN", "HLA-DRA", "FCGR3A", "CDKN1C", "IFI27"), rownames(cds_m1))
if (length(m_pt_genes) > 0) {
  p_m_genes <- plot_genes_in_pseudotime(cds_m1[m_pt_genes, ], color_cells_by = "mono_subcluster", ncol = 2)
  ggsave("plots/week4/task10_3_2_mono_genes_pseudotime.png", p_m_genes, width = 9, height = 8, dpi = 300)
}

# Task 10.3.3: Alternative root
if (any(alt_mask)) {
  root_m2 <- get_root_node(cds_m, alt_mask)
  cds_m2 <- order_cells(cds_m, root_pr_nodes = root_m2)
  p_m_alt <- plot_cells(cds_m2, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE) +
    labs(title = "Task 10.3.3: Monocyte Pseudotime (Alternative Root)")
  ggsave("plots/week4/task10_3_3_mono_traj_alt_root.png", p_m_alt, width = 8, height = 6, dpi = 300)
}

saveRDS(cds_m1, "outputs/week4/week4_cds_monocytes.rds")
cat("\nCompleted Task 10.2 and Task 10.3 successfully.\n")
