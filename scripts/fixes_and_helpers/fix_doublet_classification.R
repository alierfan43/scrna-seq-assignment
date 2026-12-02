library(Seurat)
library(DoubletFinder)

w2_filt_list <- readRDS("outputs/week2/week2_norm_hvg_list.rds")
filter_table <- if (file.exists("outputs/week2/task5_1_4_filtering_table.csv")) {
  read.csv("outputs/week2/task5_1_4_filtering_table.csv", stringsAsFactors = FALSE)
} else {
  NULL
}

expected_doublet_rate <- 0.05
n_pcs_df <- 15

w2_singlet_list <- list()
doublet_summary_rows <- list()

for (sid in names(w2_filt_list)) {
  seu <- w2_filt_list[[sid]]
  all_cells <- colnames(seu)

  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = 20, verbose = FALSE)

  sweep.res.list <- DoubletFinder::paramSweep(seu, PCs = 1:n_pcs_df, sct = FALSE)
  sweep.stats <- DoubletFinder::summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- DoubletFinder::find.pK(sweep.stats)

  pk_num <- suppressWarnings(as.numeric(as.character(bcmvn$pK)))
  bc_num <- suppressWarnings(as.numeric(as.character(bcmvn$BCmetric)))
  valid <- !is.na(pk_num) & !is.na(bc_num)
  best_pk <- pk_num[valid][which.max(bc_num[valid])]

  if (is.null(seu@meta.data$seurat_clusters)) {
    seu_tmp <- FindNeighbors(seu, dims = 1:n_pcs_df, verbose = FALSE)
    seu_tmp <- FindClusters(seu_tmp, resolution = 0.5, verbose = FALSE)
    cluster_vec <- as.character(seu_tmp$seurat_clusters)
  } else {
    cluster_vec <- as.character(seu$seurat_clusters)
  }

  homotypic.prop <- DoubletFinder::modelHomotypic(cluster_vec)
  nExp_poi <- round(expected_doublet_rate * length(all_cells))
  nExp_poi.adj <- min(max(1L, as.integer(round(nExp_poi * (1 - homotypic.prop)))), max(1L, length(all_cells) - 10L))

  seu <- DoubletFinder::doubletFinder(
    seu,
    PCs = 1:n_pcs_df,
    pN = 0.25,
    pK = best_pk,
    nExp = nExp_poi.adj,
    reuse.pANN = FALSE,
    sct = FALSE
  )

  cls_idx <- grep("^DF\\.classifications", colnames(seu@meta.data))
  df_vec <- rep("Singlet", length(all_cells))

  if (length(cls_idx) > 0) {
    cls_col <- colnames(seu@meta.data)[tail(cls_idx, 1)]
    df_raw <- seu@meta.data[[cls_col]]
    if (is.data.frame(df_raw)) df_raw <- df_raw[[1]]
    cand <- trimws(as.character(df_raw))
    if (length(cand) == length(all_cells)) {
      df_vec <- cand
    }
  }

  pann_idx <- grep("^pANN", colnames(seu@meta.data))
  if (!any(df_vec == "Doublet", na.rm = TRUE) && length(pann_idx) > 0) {
    pann_col <- colnames(seu@meta.data)[tail(pann_idx, 1)]
    pann_scores <- suppressWarnings(as.numeric(seu@meta.data[[pann_col]]))
    if (length(pann_scores) == length(all_cells) && any(!is.na(pann_scores))) {
      ord <- order(pann_scores, decreasing = TRUE, na.last = TRUE)
      df_vec[ord[seq_len(nExp_poi.adj)]] <- "Doublet"
    }
  }

  is_singlet <- (df_vec != "Doublet") | is.na(df_vec)
  singlet_cells <- all_cells[is_singlet]
  if (length(singlet_cells) == 0) {
    singlet_cells <- all_cells
  }

  n_singlets <- length(singlet_cells)
  n_doublets <- length(all_cells) - n_singlets

  counts_mat <- tryCatch(
    GetAssayData(seu, assay = "RNA", layer = "counts"),
    error = function(e) GetAssayData(seu, assay = "RNA", slot = "counts")
  )
  common_cells <- intersect(colnames(counts_mat), singlet_cells)
  counts_sub <- counts_mat[, common_cells, drop = FALSE]

  meta_sub <- seu@meta.data[common_cells, , drop = FALSE]
  meta_sub$DoubletFinder_class <- "Singlet"

  seu_singlets <- CreateSeuratObject(counts = counts_sub, project = sid, meta.data = meta_sub)
  seu_singlets <- NormalizeData(seu_singlets, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  seu_singlets <- FindVariableFeatures(seu_singlets, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

  w2_singlet_list[[sid]] <- seu_singlets

  prev_row <- if (!is.null(filter_table)) filter_table[filter_table$Sample == sid, , drop = FALSE] else NULL
  cells_before_qc <- if (!is.null(prev_row) && nrow(prev_row) > 0) prev_row$Cells_Before else NA

  doublet_summary_rows[[sid]] <- data.frame(
    Sample = sid,
    Condition = seu$Condition[1],
    Cells_Before_QC = cells_before_qc,
    Cells_After_QC = length(all_cells),
    Doublets_Removed = n_doublets,
    Final_Singlets = n_singlets,
    Best_pK = best_pk,
    stringsAsFactors = FALSE
  )
}

doublet_table <- do.call(rbind, doublet_summary_rows)
print(doublet_table, row.names = FALSE)
write.csv(doublet_table, "outputs/week2/task5_3_2_doublet_summary.csv", row.names = FALSE)
saveRDS(w2_singlet_list, "outputs/week2/week2_singlets_list.rds")
