top5 <- read.csv("outputs/week2/task7_top5_markers_per_cluster.csv", stringsAsFactors = FALSE)
qc   <- read.csv("outputs/week2/task6_5_cluster_qc_summary.csv", stringsAsFactors = FALSE)
cond <- read.csv("outputs/week2/task7_condition_by_cluster_pct.csv", stringsAsFactors = FALSE)

top3_str <- sapply(unique(top5$cluster), function(cl) {
  sub_df <- top5[top5$cluster == cl, ]
  sub_df <- sub_df[order(-sub_df$avg_log2FC), ]
  paste(head(sub_df$gene, 3), collapse = ", ")
})
names(top3_str) <- as.character(unique(top5$cluster))

qc$Cluster_chr   <- as.character(qc$Cluster)
cond$Cluster_chr <- as.character(cond$Cluster)

summary_df <- merge(qc, cond[, c("Cluster_chr", "COVID", "Healthy")], by = "Cluster_chr", all.x = TRUE)
summary_df$Top3_Markers <- top3_str[summary_df$Cluster_chr]
summary_df <- summary_df[order(as.numeric(summary_df$Cluster_chr)), ]

out_cols <- c("Cluster", "n_cells", "COVID", "Healthy", "Top_Sample", "Top_Sample_Pct", "Median_Genes", "Median_MT_Pct", "Top3_Markers")
print(summary_df[, out_cols], row.names = FALSE)
write.csv(summary_df[, out_cols], "outputs/week2/task7_cluster_annotation_overview.csv", row.names = FALSE)
