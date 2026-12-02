# ==============================================================================
# Project 1: Single-Cell RNA-seq Analysis - Week 1 (Tasks 1 - 4)
# ==============================================================================

# Create required directories for data, plots, and outputs
dir.create("data", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week1", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week1", showWarnings = FALSE, recursive = TRUE)

# Load required libraries
library(Seurat)
library(ggplot2)

# ------------------------------------------------------------------------------
# Step 0: Extract Archive if Not Already Extracted
# ------------------------------------------------------------------------------
w1_data_dir <- "data/scratch/icbb/igunduz/SCB2526/project_1/final_data"

if (!dir.exists(w1_data_dir)) {
  archive_path <- "project1 (1).tar.gz"
  if (!file.exists(archive_path)) {
    found <- list.files(
      path = c(".", "~/Downloads"),
      pattern = "\\.(tar\\.gz|tgz|zip)$",
      full.names = TRUE,
      ignore.case = TRUE
    )
    stopifnot("Archive file not found." = length(found) > 0)
    archive_path <- found[1]
  }
  if (grepl("\\.zip$", archive_path, ignore.case = TRUE)) {
    unzip(archive_path, exdir = "data")
  } else {
    untar(archive_path, exdir = "data")
  }
}

rds_files <- sort(list.files(w1_data_dir, pattern = "\\.rds$", full.names = TRUE))
stopifnot("Expected 4 sample RDS files." = length(rds_files) == 4)

# ------------------------------------------------------------------------------
# Task 1 & Task 2: Choose Count Matrix ('exon'), Build Seurat Objects & Metadata
# ------------------------------------------------------------------------------
# Sample metadata table from Assignment Table 1
sample_meta_df <- data.frame(
  Sample = c("COVID556", "COVID557", "COVID558", "HIP043"),
  Donor = c("C2", "C3", "C4", "H4"),
  Sex = c("M", "M", "M", "M"),
  Condition = c("COVID", "COVID", "COVID", "Healthy"),
  stringsAsFactors = FALSE
)

# Helper to map each file path to its sample ID
infer_sample_id <- function(path) {
  if (grepl("_556_", path)) return("COVID556")
  if (grepl("_557_", path)) return("COVID557")
  if (grepl("_558_", path)) return("COVID558")
  if (grepl("HIP043", path)) return("HIP043")
  stop("Unknown sample in file: ", path)
}

raw_matrices_list <- list()
seurat_list <- list()
summary_rows <- list()

for (f in rds_files) {
  sid <- infer_sample_id(f)
  mats <- readRDS(f)
  raw_matrices_list[[sid]] <- mats

  # Choose 'exon' count matrix for downstream analysis
  exon_mat <- mats[["exon"]]

  # Create Seurat object per sample
  seu <- CreateSeuratObject(counts = exon_mat, project = sid)

  # Add sample metadata from Table 1 to every cell
  meta_row <- sample_meta_df[sample_meta_df$Sample == sid, , drop = FALSE]
  seu$Sample <- meta_row$Sample
  seu$Donor <- meta_row$Donor
  seu$Sex <- meta_row$Sex
  seu$Condition <- meta_row$Condition

  seurat_list[[sid]] <- seu

  # Compute total UMIs across each of the three matrices
  umi_exon <- sum(mats[["exon"]])
  umi_intron <- sum(mats[["intron"]])
  umi_spanning <- sum(mats[["spanning"]])

  summary_rows[[sid]] <- data.frame(
    Sample = sid,
    Donor = meta_row$Donor,
    Sex = meta_row$Sex,
    Condition = meta_row$Condition,
    UMI_exon = umi_exon,
    UMI_intron = umi_intron,
    UMI_spanning = umi_spanning,
    n_cells = ncol(exon_mat),
    n_genes = nrow(exon_mat),
    stringsAsFactors = FALSE
  )
}

# Order list consistently with Table 1
sample_order <- sample_meta_df$Sample
seurat_list <- seurat_list[sample_order]
summary_table <- do.call(rbind, summary_rows[sample_order])

# ------------------------------------------------------------------------------
# Task 3: Report Raw-Data Information, Metadata Computation & UMI Histograms
# ------------------------------------------------------------------------------
cat("\n=== Task 3.1: Raw-Data Summary Table ===\n")
print(summary_table, row.names = FALSE)
write.csv(summary_table, file = "outputs/week1/task3_1_raw_data_summary.csv", row.names = FALSE)

cat("\n=== Metadata Columns & Verification of nCount_RNA / nFeature_RNA ===\n")
print(colnames(seurat_list[[1]]@meta.data))
print(head(seurat_list[[1]]@meta.data, 5))

# Verify that nCount_RNA == colSums(exon) and nFeature_RNA == colSums(exon > 0)
for (sid in names(seurat_list)) {
  mat <- raw_matrices_list[[sid]][["exon"]]
  md <- seurat_list[[sid]]@meta.data
  max_diff_count <- max(abs(md$nCount_RNA - Matrix::colSums(mat)))
  max_diff_feat <- max(abs(md$nFeature_RNA - Matrix::colSums(mat > 0)))
  cat(
    sprintf(
      "%s -> max diff nCount_RNA: %g | max diff nFeature_RNA: %g\n",
      sid, max_diff_count, max_diff_feat
    )
  )
}

# Task 3.3: Histogram of UMIs per cell for each sample (log10 x-axis)
umi_df <- do.call(rbind, lapply(names(seurat_list), function(sid) {
  data.frame(
    Sample = factor(sid, levels = sample_order),
    Condition = seurat_list[[sid]]$Condition[1],
    nCount_RNA = seurat_list[[sid]]$nCount_RNA
  )
}))

p_hist <- ggplot(umi_df, aes(x = nCount_RNA)) +
  geom_histogram(bins = 60, fill = "#2C7FB8", color = "white", linewidth = 0.2) +
  scale_x_log10() +
  facet_wrap(~ Sample + Condition, scales = "free_y", ncol = 2) +
  labs(
    title = "Distribution of UMIs per Cell Across Samples (Exon Counts)",
    x = "Number of UMIs per Cell (log10 scale)",
    y = "Number of Cells"
  ) +
  theme_bw(base_size = 12)

ggsave(
  filename = "plots/week1/week1_task3_3_umi_histograms.png",
  plot = p_hist,
  width = 11,
  height = 8,
  dpi = 300
)

# ------------------------------------------------------------------------------
# Task 4: Save Seurat Objects
# ------------------------------------------------------------------------------
saveRDS(seurat_list, file = "outputs/week1/week1_seurat_list.rds")
cat("\nSaved Seurat list to: outputs/week1/week1_seurat_list.rds\n")

# Record session info
writeLines(capture.output(sessionInfo()), con = "outputs/session_info.txt")

# ==============================================================================
# WEEK 2 - Task 5.1 & 5.2: QC Metrics, Filtering, Normalization & HVG
# ==============================================================================
dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)

# Load Week 1 Seurat list
w2_seu_list <- readRDS("outputs/week1/week1_seurat_list.rds")

# ------------------------------------------------------------------------------
# Task 5.1.1 & 5.1.2: Mitochondrial % and QC Distributions (log10 for genes/UMIs)
# ------------------------------------------------------------------------------
qc_summary_list <- list()
qc_long_rows <- list()

for (sid in names(w2_seu_list)) {
  seu <- w2_seu_list[[sid]]
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  w2_seu_list[[sid]] <- seu

  qc_summary_list[[sid]] <- data.frame(
    Sample = sid,
    n_cells_raw = ncol(seu),
    min_genes = min(seu$nFeature_RNA),
    med_genes = median(seu$nFeature_RNA),
    max_genes = max(seu$nFeature_RNA),
    min_umi = min(seu$nCount_RNA),
    med_umi = median(seu$nCount_RNA),
    max_umi = max(seu$nCount_RNA),
    med_mt = round(median(seu$percent.mt), 2),
    q90_mt = round(quantile(seu$percent.mt, 0.90), 2),
    max_mt = round(max(seu$percent.mt), 2),
    stringsAsFactors = FALSE,
    row.names = NULL
  )

  qc_long_rows[[sid]] <- data.frame(
    Sample = sid,
    Condition = seu$Condition[1],
    nFeature_RNA = seu$nFeature_RNA,
    nCount_RNA = seu$nCount_RNA,
    percent.mt = seu$percent.mt,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

cat("\n=== Task 5.1.1: Pre-Filter QC Quantiles per Sample ===\n")
qc_quant_df <- do.call(rbind, qc_summary_list)
print(qc_quant_df, row.names = FALSE)

# Plot violin/jitter distributions of nFeature_RNA (log10), nCount_RNA (log10), and percent.mt
for (sid in names(w2_seu_list)) {
  seu <- w2_seu_list[[sid]]
  p_genes <- VlnPlot(seu, features = "nFeature_RNA", pt.size = 0.05) +
    scale_y_log10() +
    labs(title = paste(sid, "- Genes (log10)"), y = "Genes (log10)") +
    NoLegend()

  p_umis <- VlnPlot(seu, features = "nCount_RNA", pt.size = 0.05) +
    scale_y_log10() +
    labs(title = paste(sid, "- UMIs (log10)"), y = "UMIs (log10)") +
    NoLegend()

  p_mt <- VlnPlot(seu, features = "percent.mt", pt.size = 0.05) +
    labs(title = paste(sid, "- Mito %"), y = "percent.mt (%)") +
    NoLegend()

  p_comb <- p_genes | p_umis | p_mt
  ggsave(
    filename = file.path("plots/week2", paste0("task5_1_2_qc_vln_", sid, ".png")),
    plot = p_comb,
    width = 13,
    height = 4.5,
    dpi = 300
  )
}

# ------------------------------------------------------------------------------
# Task 5.1.3 & 5.1.4: Filtering & Before/After Cell Count Table
# Adjust thresholds per sample after inspecting plots & Week 1 UMI histograms
# ------------------------------------------------------------------------------
min_feat_cutoff <- 200
max_feat_cutoff <- 5000
min_umi_cutoff  <- 500
max_mt_cutoff   <- 25

w2_filt_list <- list()
filter_table_rows <- list()

for (sid in names(w2_seu_list)) {
  seu <- w2_seu_list[[sid]]
  n_before <- ncol(seu)

  seu_filt <- subset(
    seu,
    subset = nFeature_RNA >= min_feat_cutoff &
             nFeature_RNA <= max_feat_cutoff &
             nCount_RNA >= min_umi_cutoff &
             percent.mt <= max_mt_cutoff
  )

  n_after <- ncol(seu_filt)
  w2_filt_list[[sid]] <- seu_filt

  filter_table_rows[[sid]] <- data.frame(
    Sample = sid,
    Condition = seu$Condition[1],
    Cells_Before = n_before,
    Cells_After = n_after,
    Cells_Removed = n_before - n_after,
    Pct_Kept = round(100 * n_after / n_before, 1),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

filter_table <- do.call(rbind, filter_table_rows)
cat("\n=== Task 5.1.4: Cells Before and After Filtering ===\n")
print(filter_table, row.names = FALSE)
write.csv(filter_table, file = "outputs/week2/task5_1_4_filtering_table.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# Task 5.2: Normalization & Top 2000 Variable Features per Sample
# ------------------------------------------------------------------------------
top10_hvg_list <- list()
example_sample <- names(w2_filt_list)[1]
p_hvg_example <- NULL

for (sid in names(w2_filt_list)) {
  seu <- NormalizeData(
    w2_filt_list[[sid]],
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  seu <- FindVariableFeatures(
    seu,
    selection.method = "vst",
    nfeatures = 2000,
    verbose = FALSE
  )
  w2_filt_list[[sid]] <- seu

  top10 <- head(VariableFeatures(seu), 10)
  top10_hvg_list[[sid]] <- top10

  if (sid == example_sample) {
    p_vf <- VariableFeaturePlot(seu)
    p_hvg_example <- LabelPoints(plot = p_vf, points = top10, repel = TRUE) +
      labs(title = paste("Top 2000 Variable Features (Top 10 Labeled) -", sid))
    ggsave(
      filename = file.path("plots/week2", paste0("task5_2_2_hvg_", sid, ".png")),
      plot = p_hvg_example,
      width = 9,
      height = 6,
      dpi = 300
    )
  }
}

cat("\n=== Task 5.2.2: Top 10 Variable Genes for", example_sample, "===\n")
print(top10_hvg_list[[example_sample]])

saveRDS(w2_filt_list, file = "outputs/week2/week2_norm_hvg_list.rds")

# ==============================================================================
# ==============================================================================
# ==============================================================================
# WEEK 2 - Task 5.3: Doublet Detection & Removal with DoubletFinder
# ==============================================================================
library(DoubletFinder)

expected_doublet_rate <- 0.05
n_pcs_df <- 15

w2_singlet_list <- list()
doublet_summary_rows <- list()

for (sid in names(w2_filt_list)) {
  cat("\n--- Running DoubletFinder for sample:", sid, "---\n")
  seu <- w2_filt_list[[sid]]

  seu <- ScaleData(seu, verbose = FALSE)
  seu <- RunPCA(seu, npcs = 20, verbose = FALSE)

  sweep.res.list <- DoubletFinder::paramSweep(seu, PCs = 1:n_pcs_df, sct = FALSE)
  sweep.stats <- DoubletFinder::summarizeSweep(sweep.res.list, GT = FALSE)
  bcmvn <- DoubletFinder::find.pK(sweep.stats)

  pk_num <- suppressWarnings(as.numeric(as.character(bcmvn$pK)))
  bc_num <- suppressWarnings(as.numeric(as.character(bcmvn$BCmetric)))
  valid <- !is.na(pk_num) & !is.na(bc_num)
  stopifnot("find.pK returned no valid BCmetric rows." = any(valid))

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

  df_col <- grep("^DF\\.classifications", colnames(seu@meta.data), value = TRUE)
  stopifnot("DF.classifications column not found." = length(df_col) >= 1)
  df_col_name <- df_col[length(df_col)]
  df_vec <- as.character(seu@meta.data[, df_col_name, drop = TRUE])
  seu$DoubletFinder_class <- df_vec

  n_singlets <- sum(seu$DoubletFinder_class == "Singlet", na.rm = TRUE)
  n_doublets <- sum(seu$DoubletFinder_class == "Doublet", na.rm = TRUE)

  keep_cells <- rownames(seu@meta.data)[which(seu$DoubletFinder_class == "Singlet")]
  seu_singlets <- subset(seu, cells = keep_cells)
  w2_singlet_list[[sid]] <- seu_singlets

  prev_row <- filter_table[filter_table$Sample == sid, , drop = FALSE]
  cells_before_qc <- if (nrow(prev_row) > 0) prev_row$Cells_Before else NA
  cells_after_qc  <- ncol(seu)

  doublet_summary_rows[[sid]] <- data.frame(
    Sample = sid,
    Condition = seu$Condition[1],
    Cells_Before_QC = cells_before_qc,
    Cells_After_QC = cells_after_qc,
    Doublets_Removed = n_doublets,
    Final_Singlets = n_singlets,
    Best_pK = best_pk,
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

doublet_table <- do.call(rbind, doublet_summary_rows)
cat("\n=== Task 5.3.2: Cell Counts Before QC, After QC, Doublets Removed & Singlets Kept ===\n")
print(doublet_table, row.names = FALSE)
write.csv(doublet_table, file = "outputs/week2/task5_3_2_doublet_summary.csv", row.names = FALSE)

saveRDS(w2_singlet_list, file = "outputs/week2/week2_singlets_list.rds")
