library(Seurat)
library(ggplot2)

dir.create("plots/week2", showWarnings = FALSE, recursive = TRUE)
dir.create("outputs/week2", showWarnings = FALSE, recursive = TRUE)

seu_int <- readRDS("outputs/week2/week2_annotated_ready.rds")
DefaultAssay(seu_int) <- "RNA"

# Ensure normalized data layer is present on RNA assay
data_layer <- tryCatch(
  GetAssayData(seu_int, assay = "RNA", layer = "data"),
  error = function(e) GetAssayData(seu_int, assay = "RNA", slot = "data")
)
if (all(data_layer == 0)) {
  seu_int <- NormalizeData(seu_int, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# 1. Overall DEG: COVID vs Healthy across all cells
Idents(seu_int) <- seu_int$Condition

deg_all <- FindMarkers(
  seu_int,
  ident.1 = "COVID",
  ident.2 = "Healthy",
  min.pct = 0.25,
  logfc.threshold = 0.25,
  verbose = FALSE
)
deg_all$gene <- rownames(deg_all)
deg_all <- deg_all[order(-deg_all$avg_log2FC), ]
write.csv(deg_all, "outputs/week2/task8_deg_all_covid_vs_healthy.csv", row.names = FALSE)

cat("\n=== Top 10 Upregulated in COVID (All Cells) ===\n")
print(head(deg_all[deg_all$avg_log2FC > 0, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], 10), row.names = FALSE)

cat("\n=== Top 10 Downregulated in COVID / Higher in Healthy (All Cells) ===\n")
deg_down <- deg_all[deg_all$avg_log2FC < 0, ]
deg_down <- deg_down[order(deg_down$avg_log2FC), ]
print(head(deg_down[, c("gene", "avg_log2FC", "pct.1", "pct.2", "p_val_adj")], 10), row.names = FALSE)

# Volcano plot for overall COVID vs Healthy DEG
vol_df <- deg_all
vol_df$neg_log10_padj <- -log10(pmax(vol_df$p_val_adj, 1e-300))
vol_df$Regulation <- ifelse(
  vol_df$p_val_adj < 0.05 & vol_df$avg_log2FC > 0.5, "Up in COVID",
  ifelse(vol_df$p_val_adj < 0.05 & vol_df$avg_log2FC < -0.5, "Down in COVID", "Not Significant")
)

top_labels <- unique(c(
  head(vol_df$gene[vol_df$avg_log2FC > 0], 8),
  head(deg_down$gene, 8)
))
vol_df$label <- ifelse(vol_df$gene %in% top_labels, vol_df$gene, NA)

p_vol <- ggplot(vol_df, aes(x = avg_log2FC, y = neg_log10_padj, color = Regulation)) +
  geom_point(alpha = 0.7, size = 1.6) +
  scale_color_manual(values = c("Up in COVID" = "#D73027", "Down in COVID" = "#4575B4", "Not Significant" = "grey75")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  ggrepel::geom_text_repel(aes(label = label), max.overlaps = 20, size = 3.2, show.legend = FALSE) +
  labs(
    title = "Differential Expression: COVID vs. Healthy (All Cells)",
    x = "log2 Fold Change (COVID / Healthy)",
    y = "-log10(Adjusted p-value)"
  ) +
  theme_bw(base_size = 12)

ggsave("plots/week2/task8_volcano_covid_vs_healthy.png", p_vol, width = 9.5, height = 6.5, dpi = 300)

# 2. Within-cluster DEG (COVID vs Healthy) for major clusters with enough cells in both conditions
cluster_deg_list <- list()
for (cl in levels(seu_int$louvain_clusters)) {
  sub_seu <- subset(seu_int, subset = louvain_clusters == cl)
  n_cov <- sum(sub_seu$Condition == "COVID")
  n_hea <- sum(sub_seu$Condition == "Healthy")
  if (n_cov >= 30 && n_hea >= 30) {
    Idents(sub_seu) <- sub_seu$Condition
    m_cl <- tryCatch(
      FindMarkers(sub_seu, ident.1 = "COVID", ident.2 = "Healthy", min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE),
      error = function(e) NULL
    )
    if (!is.null(m_cl) && nrow(m_cl) > 0) {
      m_cl$gene <- rownames(m_cl)
      m_cl$cluster <- cl
      m_cl$n_COVID <- n_cov
      m_cl$n_Healthy <- n_hea
      cluster_deg_list[[cl]] <- m_cl
    }
  }
}

if (length(cluster_deg_list) > 0) {
  deg_by_cluster <- do.call(rbind, cluster_deg_list)
  write.csv(deg_by_cluster, "outputs/week2/task8_deg_by_cluster_covid_vs_healthy.csv", row.names = FALSE)
  cat("\nSaved within-cluster DEG table for", length(cluster_deg_list), "clusters.\n")
}

cat("\nCompleted COVID vs Healthy DEG analysis successfully.\n")
