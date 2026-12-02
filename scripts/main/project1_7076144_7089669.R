# ==============================================================================
# Single Cell Bioinformatics 2026-27 — Project 1: scRNA-seq Analysis
# Complete Reproducible Pipeline (Week 1 to Week 4)
# Note: Rename this file to project1_<matno1>_<matno2>.R before submission
# ==============================================================================

# 0. Setup & Libraries ---------------------------------------------------------
suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(DoubletFinder)
  library(SingleR)
  library(celldex)
  library(enrichR)
  library(monocle3)
  library(SeuratWrappers)
  library(CellChat)
  library(igraph)
  library(ggrepel)
})

set.seed(42)

dir.create("outputs/week1", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week4", showWarnings = FALSE, recursive = TRUE)

dir.create("plots/week1", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week4", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# WEEK 1: Data Loading, Metadata, Raw Data Summary & Checkpoints
# ==============================================================================

# Task 1 & 2: Load Exon Count Matrices & Add Sample Metadata (Table 1) ---------
sample_meta <- data.frame(
  Sample    = c("COVID556", "COVID557", "COVID558", "HIP043"),
  Donor     = c("C2", "C3", "C4", "H4"),
  Sex       = c("M", "M", "M", "M"),
  Condition = c("COVID", "COVID", "COVID", "Healthy"),
  stringsAsFactors = FALSE
)

# Locate extracted sample directories under data/
data_root <- "data"
all_files <- list.files(data_root, recursive = TRUE, full.names = TRUE)

seurat_list <- list()
raw_summary_rows <- list()

for (i in seq_len(nrow(sample_meta))) {
  sid <- sample_meta$Sample[i]
  s_files <- grep(sid, all_files, value = TRUE)

  exon_file <- grep("exon", s_files, value = TRUE, ignore.case = TRUE)[1]
  intr_file <- grep("intron", s_files, value = TRUE, ignore.case = TRUE)[1]
  span_file <- grep("spanning", s_files, value = TRUE, ignore.case = TRUE)[1]

  read_count_mat <- function(f) {
    if (is.na(f) || !file.exists(f)) return(NULL)
    if (grepl("\\.rds$", f, ignore.case = TRUE)) {
      return(readRDS(f))
    } else if (grepl("\\.h5$", f, ignore.case = TRUE)) {
      return(Read10X_h5(f))
    } else {
      df <- read.table(f, header = TRUE, row.names = 1, sep = "\t", check.names = FALSE)
      return(as.matrix(df))
    }
  }

  mat_exon <- read_count_mat(exon_file)
  mat_intr <- read_count_mat(intr_file)
  mat_span <- read_count_mat(span_file)

  # Construct Seurat object from Exon matrix (mature mRNA transcripts)
  seu <- CreateSeuratObject(counts = mat_exon, project = sid)
  seu$Sample    <- sample_meta$Sample[i]
  seu$Donor     <- sample_meta$Donor[i]
  seu$Sex       <- sample_meta$Sex[i]
  seu$Condition <- sample_meta$Condition[i]

  seurat_list[[sid]] <- seu

  raw_summary_rows[[sid]] <- data.frame(
    Sample        = sid,
    Donor         = sample_meta$Donor[i],
    Sex           = sample_meta$Sex[i],
    Condition     = sample_meta$Condition[i],
    UMIs_Exon     = sum(mat_exon),
    UMIs_Intron   = if (!is.null(mat_intr)) sum(mat_intr) else NA,
    UMIs_Spanning = if (!is.null(mat_span)) sum(mat_span) else NA,
    Num_Cells     = ncol(seu),
    Num_Genes     = nrow(seu),
    stringsAsFactors = FALSE
  )
}

# Task 3: Raw-data Summary Table & UMI Histograms ------------------------------
raw_summary_df <- do.call(rbind, raw_summary_rows)
write.csv(raw_summary_df, "outputs/week1/task3_1_raw_data_summary.csv", row.names = FALSE)
print(raw_summary_df, row.names = FALSE)

umi_plots <- lapply(names(seurat_list), function(sid) {
  df <- seurat_list[[sid]]@meta.data
  ggplot(df, aes(x = nCount_RNA)) +
    geom_histogram(bins = 50, fill = "#2B5C8F", color = "white") +
    scale_x_log10() +
    labs(title = paste("UMIs per Cell -", sid), x = "UMIs per cell (log10)", y = "Cell count") +
    theme_bw()
})
p_w1_hist <- patchwork::wrap_plots(umi_plots, ncol = 2)
ggsave("plots/week1/task3_3_umi_histograms.png", p_w1_hist, width = 12, height = 8, dpi = 300)

# Task 4: Save Week 1 Seurat Objects -------------------------------------------
saveRDS(seurat_list, "outputs/week1/week1_seurat_list.rds")


# ==============================================================================
# WEEK 2: QC, Normalization, HVG, DoubletFinder, Merge vs Integration & Clustering
# ==============================================================================

# Task 5.1: Quality Control and Filtering --------------------------------------
qc_plots <- list()
qc_counts <- list()
filtered_list <- list()

for (sid in names(seurat_list)) {
  seu <- seurat_list[[sid]]
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")

  p_vln <- VlnPlot(seu, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0.1) &
    scale_y_log10()
  qc_plots[[sid]] <- p_vln

  n_before <- ncol(seu)
  # Sample-appropriate QC cut-offs
  seu_filt <- subset(
    seu,
    subset = nFeature_RNA > 200 & nFeature_RNA < 5000 &
             nCount_RNA > 500 & nCount_RNA < 25000 &
             percent.mt < 15
  )
  n_after <- ncol(seu_filt)
  filtered_list[[sid]] <- seu_filt

  qc_counts[[sid]] <- data.frame(
    Sample          = sid,
    Condition       = as.character(seu$Condition[1]),
    Cells_Before_QC = n_before,
    Cells_After_QC  = n_after,
    stringsAsFactors = FALSE
  )
}

ggsave("plots/week2/task5_1_2_qc_violin_plots.png", patchwork::wrap_plots(qc_plots, ncol = 1), width = 12, height = 16, dpi = 300)

# Task 5.2: Normalization and Feature Selection --------------------------------
norm_list <- list()
for (sid in names(filtered_list)) {
  seu <- filtered_list[[sid]]
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  seu <- FindVariableFeatures(seu, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  norm_list[[sid]] <- seu
}

# Plot variable features for one sample (COVID556) with top 10 labeled
top10_hvg <- head(VariableFeatures(norm_list[["COVID556"]]), 10)
p_hvg <- LabelPoints(
  plot = VariableFeaturePlot(norm_list[["COVID556"]]),
  points = top10_hvg,
  repel = TRUE
) + labs(title = "Task 5.2.2: Top 2000 Variable Features (COVID556)")
ggsave("plots/week2/task5_2_2_hvg_COVID556.png", p_hvg, width = 9, height = 6, dpi = 300)

# Task 5.3: Doublet Removal with DoubletFinder ---------------------------------
expected_doublet_rate <- 0.05
n_pcs_df <- 15
singlets_list <- list()
pk_plots <- list()
doublet_summary_rows <- list()

for (sid in names(norm_list)) {
  seu <- norm_list[[sid]]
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

  pk_plots[[sid]] <- ggplot(bcmvn, aes(x = as.numeric(as.character(pK)), y = BCmetric)) +
    geom_line() + geom_point() +
    geom_vline(xintercept = best_pk, linetype = "dashed", color = "red") +
    labs(title = paste("pK Sweep -", sid, "(Best pK =", best_pk, ")"), x = "pK", y = "BCmetric") +
    theme_bw()

  seu_tmp <- FindNeighbors(seu, dims = 1:n_pcs_df, verbose = FALSE)
  seu_tmp <- FindClusters(seu_tmp, resolution = 0.5, verbose = FALSE)
  homotypic.prop <- DoubletFinder::modelHomotypic(seu_tmp$seurat_clusters)

  nExp_poi <- round(expected_doublet_rate * length(all_cells))
  nExp_poi.adj <- max(1L, as.integer(round(nExp_poi * (1 - homotypic.prop))))

  seu <- DoubletFinder::doubletFinder(
    seu, PCs = 1:n_pcs_df, pN = 0.25, pK = best_pk,
    nExp = nExp_poi.adj, reuse.pANN = FALSE, sct = FALSE
  )

  pann_cols <- grep("^pANN", colnames(seu@meta.data), value = TRUE)
  pann_scores <- suppressWarnings(as.numeric(seu@meta.data[[tail(pann_cols, 1)]]))
  top_dbl <- order(pann_scores, decreasing = TRUE, na.last = TRUE)[seq_len(nExp_poi.adj)]
  is_dbl <- rep(FALSE, length(all_cells))
  is_dbl[top_dbl] <- TRUE

  keep_cells <- all_cells[!is_dbl]
  counts_mat <- GetAssayData(seu, assay = "RNA", slot = "counts")
  meta_keep <- seu@meta.data[keep_cells, , drop = FALSE]
  meta_keep$DoubletFinder_class <- "Singlet"

  seu_clean <- CreateSeuratObject(counts = counts_mat[, keep_cells, drop = FALSE], project = sid, meta.data = meta_keep)
  seu_clean <- NormalizeData(seu_clean, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  seu_clean <- FindVariableFeatures(seu_clean, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
  singlets_list[[sid]] <- seu_clean

  doublet_summary_rows[[sid]] <- cbind(
    qc_counts[[sid]],
    data.frame(
      Doublets_Removed = length(all_cells) - length(keep_cells),
      Final_Singlets   = length(keep_cells),
      Best_pK          = best_pk,
      stringsAsFactors = FALSE
    )
  )
}

ggsave("plots/week2/task5_3_1_pk_selection.png", patchwork::wrap_plots(pk_plots, ncol = 2), width = 12, height = 8, dpi = 300)
dbl_table <- do.call(rbind, doublet_summary_rows)
write.csv(dbl_table, "outputs/week2/task5_3_2_doublet_summary.csv", row.names = FALSE)
saveRDS(singlets_list, "outputs/week2/week2_singlets_list.rds")

# Task 5.4: Merging (A) vs Batch Correction / Integration (B) ------------------
sample_ids <- names(singlets_list)

# (A) Unintegrated Merge
seu_A <- merge(x = singlets_list[[1]], y = singlets_list[-1], add.cell.ids = sample_ids, project = "COVID_PBMC_Merge")
VariableFeatures(seu_A) <- SelectIntegrationFeatures(object.list = singlets_list, nfeatures = 2000)
seu_A <- ScaleData(seu_A, verbose = FALSE)
seu_A <- RunPCA(seu_A, npcs = 30, verbose = FALSE)
seu_A <- RunUMAP(seu_A, dims = 1:20, verbose = FALSE)

p_A_20 <- (DimPlot(seu_A, reduction = "umap", group.by = "Sample") + labs(title = "A (Merged, 20 PCs) - Sample")) |
          (DimPlot(seu_A, reduction = "umap", group.by = "Condition") + labs(title = "A (Merged, 20 PCs) - Condition"))
ggsave("plots/week2/task5_4A_merge_umap_20pcs.png", p_A_20, width = 14, height = 6, dpi = 300)

# (B) Seurat Integration
anchors <- FindIntegrationAnchors(object.list = singlets_list, anchor.features = 2000, dims = 1:20, verbose = FALSE)
seu_B <- IntegrateData(anchorset = anchors, dims = 1:20, verbose = FALSE)
DefaultAssay(seu_B) <- "integrated"
seu_B <- ScaleData(seu_B, verbose = FALSE)
seu_B <- RunPCA(seu_B, npcs = 30, verbose = FALSE)
seu_B <- RunUMAP(seu_B, dims = 1:20, verbose = FALSE)

p_B_20 <- (DimPlot(seu_B, reduction = "umap", group.by = "Sample") + labs(title = "B (Integrated, 20 PCs) - Sample")) |
          (DimPlot(seu_B, reduction = "umap", group.by = "Condition") + labs(title = "B (Integrated, 20 PCs) - Condition"))
ggsave("plots/week2/task5_4B_integrated_umap_20pcs.png", p_B_20, width = 14, height = 6, dpi = 300)

# Task 6.1 & 6.2: Dimensionality Reduction & Clustering (Louvain & Leiden) -----
p_elbow <- (ElbowPlot(seu_A, ndims = 30) + labs(title = "Elbow Plot - A (Merged)")) |
           (ElbowPlot(seu_B, ndims = 30) + labs(title = "Elbow Plot - B (Integrated)"))
ggsave("plots/week2/task6_1_elbow_A_and_B.png", p_elbow, width = 13, height = 5.5, dpi = 300)

n_pcs_final <- 15
find_target_louvain <- function(obj, pcs = 15, res_grid = c(0.2, 0.3, 0.4, 0.5, 0.6, 0.8)) {
  obj <- FindNeighbors(obj, dims = 1:pcs, verbose = FALSE)
  chosen_r <- 0.5
  for (r in res_grid) {
    tmp <- FindClusters(obj, resolution = r, algorithm = 1, verbose = FALSE)
    k <- length(levels(Idents(tmp)))
    if (k >= 7 && k <= 15) {
      chosen_r <- r
      break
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

p_clusters_AB <- (DimPlot(seu_A, reduction = "umap", group.by = "louvain_clusters", label = TRUE) +
                    labs(title = sprintf("A (Merged) Louvain (res=%.1f)", res_A))) |
                 (DimPlot(seu_B, reduction = "umap", group.by = "louvain_clusters", label = TRUE) +
                    labs(title = sprintf("B (Integrated) Louvain (res=%.1f)", res_B)))
ggsave("plots/week2/task6_2_1_louvain_umap_A_and_B.png", p_clusters_AB, width = 14, height = 6, dpi = 300)

# Leiden comparison on Dataset B
leiden_res <- tryCatch({
  tmp_l <- FindClusters(seu_B, resolution = res_B, algorithm = 4, verbose = FALSE)
  seu_B$leiden_clusters <- Idents(tmp_l)
  TRUE
}, error = function(e) {
  snn_name <- grep("_snn$", names(seu_B@graphs), value = TRUE)[1]
  g <- igraph::graph_from_adjacency_matrix(seu_B@graphs[[snn_name]], mode = "undirected", weighted = TRUE, diag = FALSE)
  lc <- igraph::cluster_leiden(g, resolution_parameter = res_B, objective_function = "modularity")
  seu_B$leiden_clusters <- factor(lc$membership)
  TRUE
})
write.csv(as.data.frame.matrix(table(Louvain = seu_B$louvain_clusters, Leiden = seu_B$leiden_clusters)),
          "outputs/week2/task6_2_2_louvain_vs_leiden_B.csv")

# Cluster x Sample tables for A and B
write.csv(as.data.frame.matrix(table(Cluster = seu_A$louvain_clusters, Sample = seu_A$Sample)),
          "outputs/week2/task6_2_3_cluster_by_sample_A.csv")
write.csv(as.data.frame.matrix(table(Cluster = seu_B$louvain_clusters, Sample = seu_B$Sample)),
          "outputs/week2/task6_2_3_cluster_by_sample_B.csv")

saveRDS(seu_A, "outputs/week2/week2_merged_clustered.rds")
saveRDS(seu_B, "outputs/week2/week2_integrated_clustered.rds")


# ==============================================================================
# WEEK 3: Cell Type Annotation, Proportions, Differential Expression & GO
# ==============================================================================

# Task 7.1: Automatic Annotation with SingleR (HumanPrimaryCellAtlasData) ----
ref_hpca <- celldex::HumanPrimaryCellAtlasData()
for (nm in c("A", "B")) {
  obj <- if (nm == "A") seu_A else seu_B
  DefaultAssay(obj) <- "RNA"
  obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  mat_test <- GetAssayData(obj, assay = "RNA", slot = "data")
  pred <- SingleR(test = mat_test, ref = ref_hpca, labels = ref_hpca$label.main)
  obj$SingleR_label <- pred$labels[match(colnames(obj), rownames(pred))]

  p_sr <- DimPlot(obj, reduction = "umap", group.by = "SingleR_label", label = TRUE, repel = TRUE) +
    labs(title = sprintf("Task 7.1: SingleR (HPCA) - Dataset %s", nm)) + NoLegend()
  ggsave(sprintf("plots/week3/task7_1_singler_umap_%s.png", nm), p_sr, width = 10, height = 7, dpi = 300)

  if (nm == "A") seu_A <- obj else seu_B <- obj
}

# Task 7.2 & 7.3: Dataset Choice (Dataset B, RNA Assay) & Manual Annotation ----
seu <- seu_B
DefaultAssay(seu) <- "RNA"
Idents(seu) <- seu$louvain_clusters

markers <- FindAllMarkers(seu, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
write.csv(markers, "outputs/week3/task7_3_all_markers_B.csv", row.names = FALSE)

top5 <- markers %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5, with_ties = FALSE) %>%
  ungroup()
write.csv(top5, "outputs/week3/task7_3_top5_markers_B.csv", row.names = FALSE)

t2_genes <- c(
  "CD3D", "CD3E", "IL7R", "CD4", "CD8A", "CD8B", "TRDC", "TRGC2",
  "GNLY", "NKG7", "KLRD1", "KLRF1",
  "MS4A1", "CD79A", "CD19", "IGJ", "MZB1", "XBP1",
  "CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "MS4A7", "LST1",
  "CD1C", "FCER1A", "CLEC10A", "LILRA4", "CLEC4C", "IL3RA",
  "FCGR3B", "CXCR2", "CSF3R", "PPBP", "PF4", "HBB", "HBA1", "HBA2",
  "MKI67", "TOP2A", "CD34"
)
present_t2 <- intersect(t2_genes, rownames(seu))
p_dot <- DotPlot(seu, features = present_t2) + RotatedAxis() +
  labs(title = "Task 7.3.2: Table 2 Markers Across Louvain Clusters (RNA)")
ggsave("plots/week3/task7_3_2_table2_dotplot.png", p_dot, width = 15, height = 6.5, dpi = 300)

# Manual cluster labels based on Table 2 markers
cluster_to_ct <- c(
  "0"  = "NK",
  "1"  = "CD4",
  "2"  = "B",
  "3"  = "CD14",
  "4"  = "B",
  "5"  = "PB",
  "6"  = "Prolif",
  "7"  = "Plt",
  "8"  = "RBC",
  "9"  = "HSPC",
  "10" = "Neu"
)
cl_char <- as.character(seu$louvain_clusters)
seu$manual_cluster_label <- paste0(cl_char, " (", unname(cluster_to_ct[cl_char]), ")")
seu$cell_type <- unname(cluster_to_ct[cl_char])

p_man <- DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE, repel = TRUE) +
  labs(title = "Task 7.3.3: Manual Cell Type Annotation (Dataset B)")
ggsave("plots/week3/task7_3_3_manual_annotation_umap.png", p_man, width = 10, height = 7, dpi = 300)

sep_genes <- intersect(c("CD3D", "MS4A1", "LYZ"), rownames(seu))
p_vln <- VlnPlot(seu, features = sep_genes, pt.size = 0, ncol = 3)
ggsave("plots/week3/task7_3_4_top3_markers_violin.png", p_vln, width = 13, height = 4.5, dpi = 300)
p_fmap <- FeaturePlot(seu, features = sep_genes, reduction = "umap", ncol = 3)
ggsave("plots/week3/task7_3_4_top3_markers_umap.png", p_fmap, width = 13, height = 4.5, dpi = 300)

# Task 7.4 (Bonus): Cell-Type Proportions ------------------------------------
prop_df <- as.data.frame(prop.table(table(Sample = seu$Sample, CellType = seu$cell_type), margin = 1))
colnames(prop_df) <- c("Sample", "CellType", "Proportion")
write.csv(prop_df, "outputs/week3/task7_4_celltype_proportions_by_sample.csv", row.names = FALSE)

p_prop <- ggplot(prop_df, aes(x = Sample, y = Proportion * 100, fill = CellType)) +
  geom_bar(stat = "identity") +
  labs(title = "Task 7.4: Cell-Type Proportions per Sample (%)", y = "Percentage of Cells (%)", x = "Sample") +
  theme_bw(base_size = 12)
ggsave("plots/week3/task7_4_celltype_proportions_barplot.png", p_prop, width = 9, height = 6, dpi = 300)

saveRDS(seu, "outputs/week3/week3_annotated_final.rds")

# Task 8: Differential Expression (COVID-19 vs Healthy) ------------------------
seu$ct_cond <- paste(seu$cell_type, seu$Condition, sep = "_")
Idents(seu) <- seu$ct_cond

# Task 8.1: CD14 Monocytes
deg_cd14 <- FindMarkers(seu, ident.1 = "CD14_COVID", ident.2 = "CD14_Healthy",
                        min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
deg_cd14$gene <- rownames(deg_cd14)
write.csv(deg_cd14, "outputs/week3/task8_1_deg_CD14_covid_vs_healthy.csv", row.names = FALSE)

cd14_up10 <- head(deg_cd14[order(-deg_cd14$avg_log2FC), ], 10)
cd14_dn10 <- head(deg_cd14[order(deg_cd14$avg_log2FC), ], 10)

vol_df <- deg_cd14
vol_df$neg_log10_padj <- -log10(pmax(vol_df$p_val_adj, 1e-300))
vol_df$Regulation <- ifelse(
  vol_df$p_val_adj < 0.05 & vol_df$avg_log2FC > 0.5, "Up in COVID",
  ifelse(vol_df$p_val_adj < 0.05 & vol_df$avg_log2FC < -0.5, "Down in COVID", "Not Significant")
)
lbl_genes <- unique(c(head(cd14_up10$gene, 6), head(cd14_dn10$gene, 6)))
vol_df$label <- ifelse(vol_df$gene %in% lbl_genes, vol_df$gene, NA)

p_vol <- ggplot(vol_df, aes(x = avg_log2FC, y = neg_log10_padj, color = Regulation)) +
  geom_point(alpha = 0.7, size = 1.6) +
  scale_color_manual(values = c("Up in COVID" = "#D73027", "Down in COVID" = "#4575B4", "Not Significant" = "grey75")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  ggrepel::geom_text_repel(aes(label = label), max.overlaps = 20, size = 3.2, show.legend = FALSE) +
  labs(title = "Task 8.1: CD14 Monocytes (COVID vs. Healthy)", x = "log2 Fold Change", y = "-log10(adj. p-val)") +
  theme_bw(base_size = 12)
ggsave("plots/week3/task8_1_volcano_CD14.png", p_vol, width = 9.5, height = 6.5, dpi = 300)

# Task 8.2: CD4 T, CD8 T, NK, and B cells
target_cts <- c("CD4", "CD8", "NK", "B")
summary_8_2 <- list()
all_8_2 <- list()

for (ct in target_cts) {
  i1 <- paste0(ct, "_COVID")
  i2 <- paste0(ct, "_Healthy")
  n1 <- sum(seu$ct_cond == i1)
  n2 <- sum(seu$ct_cond == i2)
  if (n1 >= 10 && n2 >= 10) {
    m_ct <- FindMarkers(seu, ident.1 = i1, ident.2 = i2, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE)
    m_ct$gene <- rownames(m_ct)
    m_ct$cell_type <- ct
    all_8_2[[ct]] <- m_ct
    n_up <- sum(m_ct$p_val_adj < 0.05 & m_ct$avg_log2FC > 0.25)
    n_dn <- sum(m_ct$p_val_adj < 0.05 & m_ct$avg_log2FC < -0.25)
    summary_8_2[[ct]] <- data.frame(
      CellType = ct, n_COVID = n1, n_Healthy = n2,
      Sig_Up = n_up, Sig_Down = n_dn, Total_Sig = n_up + n_dn,
      stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, summary_8_2), "outputs/week3/task8_2_deg_counts_by_celltype.csv", row.names = FALSE)
write.csv(do.call(rbind, all_8_2), "outputs/week3/task8_2_all_celltypes_deg.csv", row.names = FALSE)

# Task 8.3: Wilk et al. Signature DotPlot in CD14 Monocytes per Sample
cd14_sub <- subset(seu, subset = cell_type == "CD14")
Idents(cd14_sub) <- cd14_sub$Sample
wilk_genes <- c(
  "ISG15", "IFI6", "IFI27", "IFITM3", "MX1", "IFI44L",
  "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74",
  "TNF", "IL6", "IL1B", "CCL3", "CCL4", "CXCL2", "CXCL8"
)
present_wilk <- intersect(wilk_genes, rownames(cd14_sub))
p_wilk <- DotPlot(cd14_sub, features = present_wilk) + RotatedAxis() +
  labs(title = "Task 8.3: Wilk et al. Signatures in CD14 Monocytes by Sample")
ggsave("plots/week3/task8_3_cd14_wilk_dotplot.png", p_wilk, width = 13, height = 5.5, dpi = 300)

# Task 9: GO Biological Process Enrichment (GO_Biological_Process_2021) --------
up_genes <- deg_cd14$gene[deg_cd14$p_val_adj < 0.05 & deg_cd14$avg_log2FC > 0.25]
dn_genes <- deg_cd14$gene[deg_cd14$p_val_adj < 0.05 & deg_cd14$avg_log2FC < -0.25]

tryCatch({
  dbs <- c("GO_Biological_Process_2021")
  if (length(up_genes) > 0) {
    res_up <- enrichr(up_genes, dbs)[["GO_Biological_Process_2021"]]
    write.csv(res_up, "outputs/week3/task9_go_up_CD14.csv", row.names = FALSE)
  }
  if (length(dn_genes) > 0) {
    res_dn <- enrichr(dn_genes, dbs)[["GO_Biological_Process_2021"]]
    write.csv(res_dn, "outputs/week3/task9_go_down_CD14.csv", row.names = FALSE)
  }
}, error = function(e) {
  message("EnrichR skipped (offline): ", conditionMessage(e))
})


# ==============================================================================
# WEEK 4: Trajectory Analysis (Monocle3) & Cell-Cell Communication (CellChat)
# ==============================================================================

# Task 10.1: All-cells Trajectory Graph in Monocle3 ----------------------------
cds_all <- as.cell_data_set(seu)
rowData(cds_all)$gene_short_name <- rownames(cds_all)
cds_all <- cluster_cells(cds_all, reduction_method = "UMAP")
cds_all <- learn_graph(cds_all, use_partition = TRUE)

ggsave("plots/week4/task10_1_monocle3_partitions_umap.png",
       plot_cells(cds_all, color_cells_by = "partition", label_groups_by_cluster = FALSE),
       width = 10, height = 7, dpi = 300)
ggsave("plots/week4/task10_1_monocle3_celltypes_umap.png",
       plot_cells(cds_all, color_cells_by = "cell_type", label_groups_by_cluster = FALSE),
       width = 10, height = 7, dpi = 300)
saveRDS(cds_all, "outputs/week4/week4_cds_all_cells.rds")

get_root_node <- function(cds_obj, cell_mask) {
  pr_graph_aux <- principal_graph_aux(cds_obj)[["UMAP"]]
  pr_graph <- principal_graph(cds_obj)[["UMAP"]]
  closest_vertex <- as.matrix(pr_graph_aux$pr_graph_cell_proj_closest_vertex[colnames(cds_obj), ])
  cells_in_group <- colnames(cds_obj)[cell_mask]
  root_pr_nodes <- igraph::V(pr_graph)[closest_vertex[cells_in_group, ]]$name
  root_pr_nodes <- root_pr_nodes[!is.na(root_pr_nodes)]
  names(sort(table(root_pr_nodes), decreasing = TRUE))[1]
}

# Task 10.2: B cells -> Plasmablasts Trajectory --------------------------------
b_pb <- subset(seu, subset = cell_type %in% c("B", "PB"))
b_pb <- NormalizeData(b_pb, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
b_pb <- FindVariableFeatures(b_pb, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
b_pb <- ScaleData(b_pb, verbose = FALSE)
b_pb <- RunPCA(b_pb, npcs = 20, verbose = FALSE)
b_pb <- RunUMAP(b_pb, dims = 1:15, verbose = FALSE)
b_pb <- FindNeighbors(b_pb, dims = 1:15, verbose = FALSE)
b_pb <- FindClusters(b_pb, resolution = 0.3, verbose = FALSE)
b_pb$b_subcluster <- Idents(b_pb)

cds_b <- as.cell_data_set(b_pb)
rowData(cds_b)$gene_short_name <- rownames(cds_b)
cds_b <- cluster_cells(cds_b, reduction_method = "UMAP")
cds_b <- learn_graph(cds_b, use_partition = FALSE)
root_b <- get_root_node(cds_b, colData(cds_b)$cell_type == "B")
cds_b <- order_cells(cds_b, root_pr_nodes = root_b)

ggsave("plots/week4/task10_2_2_b_pb_trajectory_subcluster.png",
       plot_cells(cds_b, color_cells_by = "b_subcluster", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_2_2_b_pb_trajectory_pseudotime.png",
       plot_cells(cds_b, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)

b_pt_genes <- intersect(c("TCL1A", "MS4A1", "MKI67", "PRDM1", "XBP1", "MZB1"), rownames(cds_b))
ggsave("plots/week4/task10_2_3_b_pb_genes_pseudotime.png",
       plot_genes_in_pseudotime(cds_b[b_pt_genes, ], color_cells_by = "b_subcluster", ncol = 2),
       width = 9, height = 8, dpi = 300)
saveRDS(cds_b, "outputs/week4/week4_cds_b_pb.rds")

# Task 10.3: Monocytes Trajectory ----------------------------------------------
mono <- subset(seu, subset = cell_type == "CD14")
mono <- NormalizeData(mono, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
mono <- FindVariableFeatures(mono, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
mono <- ScaleData(mono, verbose = FALSE)
mono <- RunPCA(mono, npcs = 20, verbose = FALSE)
mono <- RunUMAP(mono, dims = 1:15, verbose = FALSE)
mono <- FindNeighbors(mono, dims = 1:15, verbose = FALSE)
mono <- FindClusters(mono, resolution = 0.3, verbose = FALSE)
mono$mono_subcluster <- Idents(mono)

cds_m <- as.cell_data_set(mono)
rowData(cds_m)$gene_short_name <- rownames(cds_m)
cds_m <- cluster_cells(cds_m, reduction_method = "UMAP")
cds_m <- learn_graph(cds_m, use_partition = FALSE)

expr_s100 <- as.numeric(logcounts(cds_m)["S100A8", ])
root_m1 <- get_root_node(cds_m, expr_s100 >= quantile(expr_s100, 0.75, na.rm = TRUE))
cds_m1 <- order_cells(cds_m, root_pr_nodes = root_m1)

ggsave("plots/week4/task10_3_2_mono_traj_subcluster.png",
       plot_cells(cds_m1, color_cells_by = "mono_subcluster", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_3_2_mono_traj_pseudotime.png",
       plot_cells(cds_m1, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)
ggsave("plots/week4/task10_3_2_mono_traj_sample.png",
       plot_cells(cds_m1, color_cells_by = "Sample", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)

m_pt_genes <- intersect(c("S100A8", "VCAN", "HLA-DRA", "FCGR3A", "CDKN1C", "IFI27"), rownames(cds_m1))
ggsave("plots/week4/task10_3_2_mono_genes_pseudotime.png",
       plot_genes_in_pseudotime(cds_m1[m_pt_genes, ], color_cells_by = "mono_subcluster", ncol = 2),
       width = 9, height = 8, dpi = 300)

root_m2 <- get_root_node(cds_m, expr_s100 <= quantile(expr_s100, 0.25, na.rm = TRUE))
cds_m2 <- order_cells(cds_m, root_pr_nodes = root_m2)
ggsave("plots/week4/task10_3_3_mono_traj_alt_root.png",
       plot_cells(cds_m2, color_cells_by = "pseudotime", label_groups_by_cluster = FALSE),
       width = 8, height = 6, dpi = 300)
saveRDS(cds_m1, "outputs/week4/week4_cds_monocytes.rds")

# Task 11: Cell-Cell Communication (CellChat: COVID-19 vs Healthy) -------------
seu_cc <- subset(seu, subset = cell_type != "RBC")

run_one_cellchat <- function(seu_obj, cond_name) {
  sub_obj <- subset(seu_obj, subset = Condition == cond_name)
  data_input <- GetAssayData(sub_obj, assay = "RNA", slot = "data")
  meta_df <- data.frame(labels = as.character(sub_obj$cell_type), row.names = colnames(sub_obj))

  cc <- createCellChat(object = data_input, meta = meta_df, group.by = "labels")
  cc@DB <- CellChatDB.human
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc)
  cc <- identifyOverExpressedInteractions(cc)
  cc <- computeCommunProb(cc, type = "triMean")
  cc <- filterCommunication(cc, min.cells = 10)
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)
  cc <- netAnalysis_computeCentrality(cc, slot.name = "netP")
  cc
}

cc_healthy <- run_one_cellchat(seu_cc, "Healthy")
cc_covid   <- run_one_cellchat(seu_cc, "COVID")

all_levels <- union(levels(cc_healthy@idents), levels(cc_covid@idents))
cc_h_lifted <- liftCellChat(cc_healthy, group.new = all_levels)
cc_c_lifted <- liftCellChat(cc_covid,   group.new = all_levels)

cc_merged <- mergeCellChat(list(Healthy = cc_h_lifted, COVID = cc_c_lifted), add.names = c("Healthy", "COVID"))
saveRDS(cc_merged, "outputs/week4/cellchat_merged_lifted.rds")

# Task 11.1: Total number & strength bar plot
p_comp <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2))
ggsave("plots/week4/task11_1_compare_interactions.png", p_comp, width = 9, height = 5.5, dpi = 300)

# Task 11.2: Differential number and strength circle plots
png("plots/week4/task11_2_diff_interactions_count_weight.png", width = 2600, height = 1200, res = 250)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "count")
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "weight")
dev.off()

# Task 11.3: Rank signaling pathways & MHC-II inspection
p_rank <- rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE, return.data = TRUE)
write.csv(p_rank$signaling.contribution, "outputs/week4/task11_3_ranknet_pathways.csv", row.names = FALSE)
ggsave("plots/week4/task11_3_ranknet_pathways.png", p_rank$gg.obj, width = 8.5, height = 9.5, dpi = 300)

mhc2_hea <- subsetCommunication(cc_h_lifted, signaling = "MHC-II")
write.csv(mhc2_hea, "outputs/week4/task11_3_MHC-II_healthy.csv", row.names = FALSE)
