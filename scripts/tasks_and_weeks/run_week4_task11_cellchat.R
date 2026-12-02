library(Seurat)
library(ggplot2)

dir.create("outputs/week4", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week4", showWarnings = FALSE, recursive = TRUE)

seu <- readRDS("outputs/week3/week3_annotated_final.rds")
DefaultAssay(seu) <- "RNA"

dl <- tryCatch(GetAssayData(seu, assay = "RNA", layer = "data"), error = function(e) GetAssayData(seu, assay = "RNA", slot = "data"))
if (all(dl == 0)) {
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Exclude RBCs as specified in Task 11.1
seu_cc <- subset(seu, subset = cell_type != "RBC")

has_cellchat <- requireNamespace("CellChat", quietly = TRUE)
if (!has_cellchat) {
  cat("Package 'CellChat' is not installed in this environment.\n")
  quit(save = "no")
}

library(CellChat)

run_one_cellchat <- function(seu_obj, cond_name) {
  sub_obj <- subset(seu_obj, subset = Condition == cond_name)
  data_input <- tryCatch(
    GetAssayData(sub_obj, assay = "RNA", layer = "data"),
    error = function(e) GetAssayData(sub_obj, assay = "RNA", slot = "data")
  )
  meta_df <- data.frame(
    labels = as.character(sub_obj$cell_type),
    row.names = colnames(sub_obj),
    stringsAsFactors = FALSE
  )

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

saveRDS(cc_healthy, "outputs/week4/cellchat_healthy.rds")
saveRDS(cc_covid,   "outputs/week4/cellchat_covid.rds")

cc_list <- list(Healthy = cc_healthy, COVID = cc_covid)
cc_merged <- mergeCellChat(cc_list, add.names = names(cc_list))
saveRDS(cc_merged, "outputs/week4/cellchat_merged.rds")

# Task 11.1: Total number & strength bar plot
p_comp <- compareInteractions(cc_merged, show.legend = FALSE, group = c(1, 2))
ggsave("plots/week4/task11_1_compare_interactions.png", p_comp, width = 9, height = 5.5, dpi = 300)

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

mhc2_pairs_cov <- subsetCommunication(cc_covid, signaling = "MHC-II")
mhc2_pairs_hea <- subsetCommunication(cc_healthy, signaling = "MHC-II")
write.csv(mhc2_pairs_cov, "outputs/week4/task11_3_mhc2_pairs_covid.csv", row.names = FALSE)
write.csv(mhc2_pairs_hea, "outputs/week4/task11_3_mhc2_pairs_healthy.csv", row.names = FALSE)

cat("\n=== Task 11.3: MHC-II Pairs Count (COVID vs Healthy) ===\n")
cat("COVID MHC-II interactions:", nrow(mhc2_pairs_cov), "| Healthy MHC-II interactions:", nrow(mhc2_pairs_hea), "\n")
if (nrow(mhc2_pairs_cov) > 0) {
  print(head(unique(mhc2_pairs_cov[, c("source", "target", "ligand", "receptor", "prob")]), 15), row.names = FALSE)
}

cat("\nCompleted Task 11 (CellChat) successfully.\n")
