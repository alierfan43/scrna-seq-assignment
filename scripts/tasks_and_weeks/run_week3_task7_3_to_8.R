library(Seurat)
library(ggplot2)

dir.create("outputs/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week3", showWarnings = FALSE, recursive = TRUE)

seu <- readRDS("outputs/week3/week3_B_markers_ready.rds")
DefaultAssay(seu) <- "RNA"

dl <- tryCatch(GetAssayData(seu, assay = "RNA", layer = "data"), error = function(e) GetAssayData(seu, assay = "RNA", slot = "data"))
if (all(dl == 0)) {
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Manual annotation labels per cluster (Table 2 abbreviations)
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

# Task 7.3.3: Manual annotation UMAP
p_man <- DimPlot(seu, reduction = "umap", group.by = "cell_type", label = TRUE, repel = TRUE) +
  labs(title = "Task 7.3.3: Manual Cell Type Annotation (Dataset B)")
ggsave("plots/week3/task7_3_3_manual_annotation_umap.png", p_man, width = 10, height = 7, dpi = 300)

# Task 7.4 (Bonus): Cell-type proportions per sample & bar plot
prop_df <- as.data.frame(prop.table(table(Sample = seu$Sample, CellType = seu$cell_type), margin = 1))
colnames(prop_df) <- c("Sample", "CellType", "Proportion")
write.csv(prop_df, "outputs/week3/task7_4_celltype_proportions_by_sample.csv", row.names = FALSE)

p_prop <- ggplot(prop_df, aes(x = Sample, y = Proportion * 100, fill = CellType)) +
  geom_bar(stat = "identity") +
  labs(title = "Task 7.4: Cell-Type Proportions per Sample (%)", y = "Percentage of Cells (%)", x = "Sample") +
  theme_bw(base_size = 12)
ggsave("plots/week3/task7_4_celltype_proportions_barplot.png", p_prop, width = 9, height = 6, dpi = 300)

# Task 8.1: CD14 monocytes COVID vs Healthy + Volcano plot + Top 10 up/down
seu$ct_cond <- paste(seu$cell_type, seu$Condition, sep = "_")
Idents(seu) <- seu$ct_cond

deg_cd14 <- FindMarkers(
  seu,
  ident.1 = "CD14_COVID",
  ident.2 = "CD14_Healthy",
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)
deg_cd14$gene <- rownames(deg_cd14)
write.csv(deg_cd14, "outputs/week3/task8_1_deg_CD14_covid_vs_healthy.csv", row.names = FALSE)

cd14_up10 <- head(deg_cd14[order(-deg_cd14$avg_log2FC), ], 10)
cd14_dn10 <- head(deg_cd14[order(deg_cd14$avg_log2FC), ], 10)

cat("\n=== Task 8.1: Top 10 Upregulated in COVID (CD14 Monocytes) ===\n")
print(cd14_up10[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], row.names = FALSE)

cat("\n=== Task 8.1: Top 10 Downregulated in COVID (CD14 Monocytes) ===\n")
print(cd14_dn10[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], row.names = FALSE)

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

# Task 8.2: Repeat for CD4 T, CD8 T, NK, and B cells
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

if (length(summary_8_2) > 0) {
  df_8_2 <- do.call(rbind, summary_8_2)
  write.csv(df_8_2, "outputs/week3/task8_2_deg_counts_by_celltype.csv", row.names = FALSE)
  write.csv(do.call(rbind, all_8_2), "outputs/week3/task8_2_all_celltypes_deg.csv", row.names = FALSE)
  cat("\n=== Task 8.2: Significant DEG Counts (padj < 0.05, |log2FC| > 0.25) ===\n")
  print(df_8_2, row.names = FALSE)
}

saveRDS(seu, "outputs/week3/week3_annotated_final.rds")
cat("\nCompleted Task 7.3 (manual + proportions), Task 7.4, and Task 8.1-8.2.\n")
