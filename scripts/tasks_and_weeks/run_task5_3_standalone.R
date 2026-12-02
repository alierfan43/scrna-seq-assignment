library(Seurat)
library(DoubletFinder)

dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)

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
  cat("\n=== Running DoubletFinder for sample:", sid, "===\n")
  seu <- w2_filt_list[[sid]]

  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = 20, verbose = FALSE)

  sweep.res.list <- DoubletFinder::paramSweep(seu, PCs = 1:n_pcs_df, sct = FALSE)
  sweep.stats <- DoubletFinder::summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- DoubletFinder::find.pK(sweep.stats)

  pk_num <- suppressWarnings(as.numeric(as.character(bcmvn$pK)))
  bc_num <- suppressWarnings(as.numeric(as.character(bcmvn$BCmetric)))
  valid <- !is.na(pk_num) & !is.na(bc_num)
  pk_num <- pk_num[valid]
  bc_num <- bc_num[valid]

  best_idx <- which.max(bc_num)
  best_pk <- pk_num[best_idx]
  cat(sprintf("Sample %s -> Optimal pK: %g (max BCmetric: %.4f)\n", sid, best_pk, bc_num[best_idx]))

  png(
    filename = file.path("plots/week2", paste0("task5_3_1_pK_", sid, ".png")),
    width = 1400,
    height = 900,
    res = 200
  )
  plot(
    pk_num,
    bc_num,
    type = "b",
    pch = 19,
    xlab = "pK",
    ylab = "BCmetric",
    main = paste("BCmvn pK Optimization -", sid, "(best pK =", best_pk, ")")
  )
  abline(v = best_pk, col = "red", lty = 2, lwd = 2)
  dev.off()

  annotations <- seu@meta.data$seurat_clusters
  if (is.null(annotations)) {
    seu <- FindNeighbors(seu, dims = 1:n_pcs_df, verbose = FALSE)
    seu <- FindClusters(seu, resolution = 0.5, verbose = FALSE)
    annotations <- seu@meta.data$seurat_clusters
  }

  homotypic.prop <- DoubletFinder::modelHomotypic(annotations)
  nExp_poi <- round(expected_doublet_rate * ncol(seu))
  nExp_poi.adj <- round(nExp_poi * (1 - homotypic.prop))

  seu <- DoubletFinder::doubletFinder(
    seu,
    PCs = 1:n_pcs_df,
    pN = 0.25,
    pK = best_pk,
    nExp = nExp_poi.adj,
    reuse.pANN = FALSE,
    sct = FALSE
  )

  df_cols <- grep("^DF\\.classifications", colnames(seu@meta.data), value = TRUE)
  cat("Matched DF columns:", paste(df_cols, collapse = ", "), "\n")
  stopifnot("No DF.classifications column added." = length(df_cols) >= 1)

  df_col_name <- df_cols[length(df_cols)]
  raw_val <- seu@meta.data[[df_col_name]]
  if (is.data.frame(raw_val) || is.matrix(raw_val)) {
    raw_val <- as.vector(raw_val[, 1])
  }
  df_vec <- trimws(as.character(raw_val))

  cat("Classification table for", sid, ":\n")
  print(table(df_vec, useNA = "ifany"))

  if (any(df_vec == "Singlet", na.rm = TRUE)) {
    singlet_mask <- !is.na(df_vec) & (df_vec == "Singlet")
  } else {
    singlet_mask <- is.na(df_vec) | (df_vec != "Doublet")
  }

  n_singlets <- sum(singlet_mask)
  n_doublets <- ncol(seu) - n_singlets
  stopifnot("Zero cells retained after filtering doublets." = n_singlets > 0)

  seu@meta.data[["DoubletFinder_class"]] <- ifelse(singlet_mask, "Singlet", "Doublet")
  seu_singlets <- subset(seu, cells = colnames(seu)[singlet_mask])
  w2_singlet_list[[sid]] <- seu_singlets

  prev_row <- if (!is.null(filter_table)) filter_table[filter_table$Sample == sid, , drop = FALSE] else NULL
  cells_before_qc <- if (!is.null(prev_row) && nrow(prev_row) > 0) prev_row$Cells_Before else NA

  doublet_summary_rows[[sid]] <- data.frame(
    Sample = sid,
    Condition = seu$Condition[1],
    Cells_Before_QC = cells_before_qc,
    Cells_After_QC = ncol(seu),
    Doublets_Removed = n_doublets,
    Final_Singlets = n_singlets,
    Best_pK = best_pk,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

doublet_table <- do.call(rbind, doublet_summary_rows)
cat("\n=== Task 5.3.2: Doublet Summary Table ===\n")
print(doublet_table, row.names = FALSE)
write.csv(doublet_table, file = "outputs/week2/task5_3_2_doublet_summary.csv", row.names = FALSE)
saveRDS(w2_singlet_list, file = "outputs/week2/week2_singlets_list.rds")
cat("\nSaved week2_singlets_list.rds successfully.\n")
