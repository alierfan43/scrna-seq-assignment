library(Seurat)
library(ggplot2)

dir.create("outputs/week4", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week4", showWarnings = FALSE, recursive = TRUE)

seu <- readRDS("outputs/week3/week3_annotated_final.rds")
DefaultAssay(seu) <- "RNA"

has_monocle3 <- requireNamespace("monocle3", quietly = TRUE)
has_wrappers <- requireNamespace("SeuratWrappers", quietly = TRUE)

if (has_monocle3 && has_wrappers) {
  library(monocle3)
  library(SeuratWrappers)

  cds <- as.cell_data_set(seu)
  rowData(cds)$gene_short_name <- rownames(cds)

  cds <- cluster_cells(cds, reduction_method = "UMAP")
  cds <- learn_graph(cds, use_partition = TRUE)

  p_part <- plot_cells(
    cds,
    color_cells_by = "partition",
    label_groups_by_cluster = FALSE,
    group_label_size = 4
  ) + labs(title = "Task 10.1: Monocle3 Partitions on All Cells (UMAP)")
  ggsave("plots/week4/task10_1_monocle3_partitions_umap.png", p_part, width = 10, height = 7, dpi = 300)

  p_ct <- plot_cells(
    cds,
    color_cells_by = "cell_type",
    label_groups_by_cluster = FALSE,
    group_label_size = 4
  ) + labs(title = "Task 10.1: Cell Types on All-Cells Trajectory (UMAP)")
  ggsave("plots/week4/task10_1_monocle3_celltypes_umap.png", p_ct, width = 10, height = 7, dpi = 300)

  n_parts <- length(unique(partitions(cds)))
  cat("Number of monocle3 partitions across all cells:", n_parts, "\n")

  part_ct_tab <- table(Partition = as.character(partitions(cds)), CellType = as.character(colData(cds)$cell_type))
  write.csv(as.data.frame.matrix(part_ct_tab), "outputs/week4/task10_1_partition_by_celltype.csv")
  print(part_ct_tab)

  saveRDS(cds, "outputs/week4/week4_cds_all_cells.rds")
  cat("Completed Task 10.1 successfully.\n")
} else {
  cat("monocle3 or SeuratWrappers is not installed in this environment.\n")
}
