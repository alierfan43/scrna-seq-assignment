library(CellChat)
library(ggplot2)

cc_healthy <- readRDS("outputs/week4/cellchat_healthy.rds")
cc_covid   <- readRDS("outputs/week4/cellchat_covid.rds")

all_levels <- union(levels(cc_healthy@idents), levels(cc_covid@idents))
cc_h_lifted <- liftCellChat(cc_healthy, group.new = all_levels)
cc_c_lifted <- liftCellChat(cc_covid,   group.new = all_levels)

cc_merged <- mergeCellChat(list(Healthy = cc_h_lifted, COVID = cc_c_lifted), add.names = c("Healthy", "COVID"))
saveRDS(cc_merged, "outputs/week4/cellchat_merged_lifted.rds")

# Task 11.2: Differential number and strength circle plots
png("plots/week4/task11_2_diff_interactions_count_weight.png", width = 2600, height = 1200, res = 250)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "count")
netVisual_diffInteraction(cc_merged, weight.scale = TRUE, measure = "weight")
dev.off()

# Task 11.3: Rank signaling pathways & inspect MHC-II
p_rank <- rankNet(cc_merged, mode = "comparison", stacked = TRUE, do.stat = TRUE, return.data = TRUE)
write.csv(p_rank$signaling.contribution, "outputs/week4/task11_3_ranknet_pathways.csv", row.names = FALSE)
ggsave("plots/week4/task11_3_ranknet_pathways.png", p_rank$gg.obj, width = 8.5, height = 9.5, dpi = 300)

mhc2_pairs_cov <- subsetCommunication(cc_c_lifted, signaling = "MHC-II")
mhc2_pairs_hea <- subsetCommunication(cc_h_lifted, signaling = "MHC-II")
write.csv(mhc2_pairs_cov, "outputs/week4/task11_3_mhc2_pairs_covid.csv", row.names = FALSE)
write.csv(mhc2_pairs_hea, "outputs/week4/task11_3_mhc2_pairs_healthy.csv", row.names = FALSE)

cat("\n=== Task 11.3: MHC-II Pairs Count (COVID vs Healthy) ===\n")
cat("COVID MHC-II interactions:", nrow(mhc2_pairs_cov), "| Healthy MHC-II interactions:", nrow(mhc2_pairs_hea), "\n")
if (nrow(mhc2_pairs_cov) > 0) {
  print(head(unique(mhc2_pairs_cov[, c("source", "target", "ligand", "receptor", "prob")]), 15), row.names = FALSE)
}
if (nrow(mhc2_pairs_hea) > 0) {
  cat("\n--- Healthy MHC-II ---\n")
  print(head(unique(mhc2_pairs_hea[, c("source", "target", "ligand", "receptor", "prob")]), 15), row.names = FALSE)
}

cat("\nFinished Task 11.2 and Task 11.3 successfully.\n")
