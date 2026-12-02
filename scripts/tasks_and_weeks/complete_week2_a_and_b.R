library(Seurat)
library(ggplot2)

dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)

# Load Week 1 raw objects if available to re-apply QC + DoubletFinder cleanly
w1_path <- if (file.exists("outputs/week1/week1_seurat_list.rds")) {
  "outputs/week1/week1_seurat_list.rds"
} else {
  NULL
}

has_doubletfinder <- requireNamespace("DoubletFinder", quietly = TRUE)

# Start from week2_singlets_list.rds or week2_norm_hvg_list.rds
src_list <- if (file.exists("outputs/week2/week2_singlets_list.rds")) {
  readRDS("outputs/week2/week2_singlets_list.rds")
} else {
  readRDS("outputs/week2/week2_norm_hvg_list.rds")
}

# Remove doublets properly if DoubletFinder is available and no doublets were flagged yet
doublet_csv_path <- "outputs/week2/task5_3_2_doublet_summary.csv"
prev_doublet_df <- if (file.exists(doublet_csv_path)) read.csv(doublet_csv_path, stringsAsFactors = FALSE) else NULL

if (has_doubletfinder && (is.null(prev_doublet_df) || sum(prev_doublet_df$Doublets_Removed, na.rm = TRUE) == 0)) {
  library(DoubletFinder)
  expected_doublet_rate <- 0.05
  n_pcs_df <- 15
  cleaned_list <- list()
  sum_rows <- list()

  for (sid in names(src_list)) {
    seu <- src_list[[sid]]
    all_cells <- colnames(seu)

    seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    seu <- ScaleData(seu, verbose = FALSE)
    seu <- RunPCA(seu, npcs = 20, verbose = FALSE)

    sweep.res.list <- DoubletFinder::paramSweep(seu, PCs = 1:n_pcs_df, sct = FALSE)
    sweep.stats <- DoubletFinder::summarizeSweep(sweep.res.list, GT = FALSE)
    bcmvn <- DoubletFinder::find.pK(sweep.stats)

    pk_num <- suppressWarnings(as.numeric(as.character(bcmvn$pK)))
    bc_num <- suppressWarnings(as.numeric(as.character(bcmvn$BCmetric)))
    valid <- !is.na(pk_num) & !is.na(bc_num)
    best_pk <- pk_num[valid][which.max(bc_num[valid])]

    seu_tmp <- FindNeighbors(seu, dims = 1:n_pcs_df, verbose = FALSE)
    seu_tmp <- FindClusters(seu_tmp, resolution = 0.5, verbose = FALSE)
    homotypic.prop <- DoubletFinder::modelHomotypic(seu_tmp$seurat_clusters)

    nExp_poi <- round(expected_doublet_rate * length(all_cells))
    nExp_poi.adj <- max(1L, as.integer(round(nExp_poi * (1 - homotypic.prop))))

    seu <- DoubletFinder::doubletFinder(
      seu,
      PCs = 1:n_pcs_df,
      pN = 0.25,
      pK = best_pk,
      nExp = nExp_poi.adj,
      reuse.pANN = FALSE,
      sct = FALSE
    )

    pann_cols <- grep("^pANN", colnames(seu@meta.data), value = TRUE)
    if (length(pann_cols) > 0) {
      pann_scores <- suppressWarnings(as.numeric(seu@meta.data[[tail(pann_cols, 1)]]))
      n_rem <- min(nExp_poi.adj, max(0L, length(all_cells) - 20L))
      top_dbl <- order(pann_scores, decreasing = TRUE, na.last = TRUE)[seq_len(n_rem)]
      is_dbl <- rep(FALSE, length(all_cells))
      is_dbl[top_dbl] <- TRUE
    } else {
      is_dbl <- rep(FALSE, length(all_cells))
    }

    keep_cells <- all_cells[!is_dbl]
    counts_mat <- tryCatch(
      GetAssayData(seu, assay = "RNA", layer = "counts"),
      error = function(e) GetAssayData(seu, assay = "RNA", slot = "counts")
    )
    common_keep <- intersect(colnames(counts_mat), keep_cells)
    meta_keep <- seu@meta.data[common_keep, , drop = FALSE]
    meta_keep$DoubletFinder_class <- "Singlet"

    seu_clean <- CreateSeuratObject(counts = counts_mat[, common_keep, drop = FALSE], project = sid, meta.data = meta_keep)
    seu_clean <- NormalizeData(seu_clean, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    seu_clean <- FindVariableFeatures(seu_clean, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    cleaned_list[[sid]] <- seu_clean

    before_qc <- if (!is.null(prev_doublet_df) && sid %in% prev_doublet_df$Sample) {
      prev_doublet_df$Cells_Before_QC[prev_doublet_df$Sample == sid][1]
    } else {
      NA
    }

    sum_rows[[sid]] <- data.frame(
      Sample = sid,
      Condition = as.character(seu$Condition[1]),
      Cells_Before_QC = before_qc,
      Cells_After_QC = length(all_cells),
      Doublets_Removed = length(all_cells) - length(common_keep),
      Final_Singlets = length(common_keep),
      Best_pK = best_pk,
      stringsAsFactors = FALSE
    )
  }

  src_list <- cleaned_list
  dbl_table <- do.call(rbind, sum_rows)
  write.csv(dbl_table, doublet_csv_path, row.names = FALSE)
  saveRDS(src_list, "outputs/week2/week2_singlets_list.rds")
  cat("\n=== Updated Doublet Removal Summary ===\n")
  print(dbl_table, row.names = FALSE)
}

sample_ids <- names(src_list)
for (sid in sample_ids) {
  seu <- src_list[[sid]]
  if (length(VariableFeatures(seu)) == 0) {
    seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  }
  src_list[[sid]] <- seu
}

# ------------------------------------------------------------------------------
# Task 5.4A: Unintegrated Merge
# ------------------------------------------------------------------------------
seu_A <- merge(
  x = src_list[[1]],
  y = src_list[-1],
  add.cell.ids = sample_ids,
  project = "COVID_PBMC_Merge"
)
VariableFeatures(seu_A) <- SelectIntegrationFeatures(object.list = src_list, nfeatures = 2000)
seu_A <- ScaleData(seu_A, verbose = FALSE)
seu_A <- RunPCA(seu_A, npcs = 30, verbose = FALSE)
seu_A <- RunUMAP(seu_A, dims = 1:20, verbose = FALSE)

p_A_20 <- (
  DimPlot(seu_A, reduction = "umap", group.by = "Sample") + labs(title = "A (Merged, 20 PCs) - Sample")
) | (
  DimPlot(seu_A, reduction = "umap", group.by = "Condition") + labs(title = "A (Merged, 20 PCs) - Condition")
)
ggsave("plots/week2/task5_4A_merge_umap_20pcs.png", p_A_20, width = 14, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# Task 5.4B: Seurat Integration
# ------------------------------------------------------------------------------
anchors <- FindIntegrationAnchors(object.list = src_list, anchor.features = 2000, dims = 1:20, verbose = FALSE)
seu_B <- IntegrateData(anchorset = anchors, dims = 1:20, verbose = FALSE)
DefaultAssay(seu_B) <- "integrated"
seu_B <- ScaleData(seu_B, verbose = FALSE)
seu_B <- RunPCA(seu_B, npcs = 30, verbose = FALSE)
seu_B <- RunUMAP(seu_B, dims = 1:20, verbose = FALSE)

p_B_20 <- (
  DimPlot(seu_B, reduction = "umap", group.by = "Sample") + labs(title = "B (Integrated, 20 PCs) - Sample")
) | (
  DimPlot(seu_B, reduction = "umap", group.by = "Condition") + labs(title = "B (Integrated, 20 PCs) - Condition")
)
ggsave("plots/week2/task5_4B_integrated_umap_20pcs.png", p_B_20, width = 14, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# Task 6.1 & 6.2: PC Selection, UMAP, Louvain (7-15 clusters) & Leiden for A & B
# ------------------------------------------------------------------------------
p_elbow <- (
  ElbowPlot(seu_A, ndims = 30) + labs(title = "Elbow Plot - A (Merged)")
) | (
  ElbowPlot(seu_B, ndims = 30) + labs(title = "Elbow Plot - B (Integrated)")
)
ggsave("plots/week2/task6_1_elbow_A_and_B.png", p_elbow, width = 13, height = 5.5, dpi = 300)

n_pcs_final <- 15

find_target_louvain <- function(obj, pcs = 15, res_grid = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
  obj <- FindNeighbors(obj, dims = 1:pcs, verbose = FALSE)
  chosen_r <- 0.5
  found <- FALSE
  for (r in res_grid) {
    tmp <- FindClusters(obj, resolution = r, algorithm = 1, verbose = FALSE)
    k <- length(levels(Idents(tmp)))
    if (k >= 7 && k <= 15 && !found) {
      chosen_r <- r
      found <- TRUE
    }
  }
  obj <- FindClusters(obj, resolution = chosen_r, algorithm = 1, verbose = FALSE)
  obj$louvain_clusters <- Idents(obj)
  attr(obj, "chosen_res") <- chosen_r
  obj
}

seu_A <- RunUMAP(seu_A, dims = 1:n_pcs_final, verbose = FALSE)
seu_A <- find_target_louvain(seu_A, pcs = n_pcs_final)
res_A <- attr(seu_A, "chosen_res")

seu_B <- RunUMAP(seu_B, dims = 1:n_pcs_final, verbose = FALSE)
seu_B <- find_target_louvain(seu_B, pcs = n_pcs_final)
res_B <- attr(seu_B, "chosen_res")

p_clusters_AB <- (
  DimPlot(seu_A, reduction = "umap", group.by = "louvain_clusters", label = TRUE) +
    labs(title = sprintf("A (Merged) Louvain (res=%.1f, k=%d)", res_A, nlevels(seu_A$louvain_clusters)))
) | (
  DimPlot(seu_B, reduction = "umap", group.by = "louvain_clusters", label = TRUE) +
    labs(title = sprintf("B (Integrated) Louvain (res=%.1f, k=%d)", res_B, nlevels(seu_B$louvain_clusters)))
)
ggsave("plots/week2/task6_2_1_louvain_umap_A_and_B.png", p_clusters_AB, width = 14, height = 6, dpi = 300)

# Leiden comparison on dataset B
leiden_res <- tryCatch({
  tmp_l <- FindClusters(seu_B, resolution = res_B, algorithm = 4, verbose = FALSE)
  seu_B$leiden_clusters <- Idents(tmp_l)
  TRUE
}, error = function(e) {
  if (requireNamespace("igraph", quietly = TRUE) && "RNA_snn" %in% names(seu_B@graphs)) {
    g <- igraph::graph_from_adjacency_matrix(seu_B@graphs$RNA_snn, mode = "undirected", weighted = TRUE, diag = FALSE)
    lc <- igraph::cluster_leiden(g, resolution_parameter = res_B, objective_function = "modularity")
    seu_B$leiden_clusters <- factor(lc$membership)
    TRUE
  } else {
    FALSE
  }
})

if (leiden_res) {
  ct_table <- as.data.frame.matrix(table(Louvain = seu_B$louvain_clusters, Leiden = seu_B$leiden_clusters))
  ct_table$Louvain_Cluster <- rownames(ct_table)
  write.csv(ct_table, "outputs/week2/task6_2_2_louvain_vs_leiden_B.csv", row.names = FALSE)
  cat("\n=== Task 6.2.2: Louvain vs Leiden (Dataset B) ===\n")
  print(table(Louvain = seu_B$louvain_clusters, Leiden = seu_B$leiden_clusters))
}

# Cluster x Sample tables for A and B
tab_A_sample <- as.data.frame.matrix(table(Cluster = seu_A$louvain_clusters, Sample = seu_A$Sample))
tab_A_sample$Cluster <- rownames(tab_A_sample)
write.csv(tab_A_sample, "outputs/week2/task6_2_3_cluster_by_sample_A.csv", row.names = FALSE)

tab_B_sample <- as.data.frame.matrix(table(Cluster = seu_B$louvain_clusters, Sample = seu_B$Sample))
tab_B_sample$Cluster <- rownames(tab_B_sample)
write.csv(tab_B_sample, "outputs/week2/task6_2_3_cluster_by_sample_B.csv", row.names = FALSE)

cat("\n=== Task 6.2.3: Cluster x Sample (A - Merged) ===\n")
print(tab_A_sample, row.names = FALSE)

cat("\n=== Task 6.2.3: Cluster x Sample (B - Integrated) ===\n")
print(tab_B_sample, row.names = FALSE)

# Save both clustered datasets for Week 3
saveRDS(seu_A, "outputs/week2/week2_merged_clustered.rds")
saveRDS(seu_B, "outputs/week2/week2_integrated_clustered.rds")
cat("\nSaved week2_merged_clustered.rds and week2_integrated_clustered.rds successfully.\n")
