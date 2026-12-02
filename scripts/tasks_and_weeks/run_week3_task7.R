library(Seurat)
library(ggplot2)

dir.create("outputs/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week3", showWarnings = FALSE, recursive = TRUE)

seu_A <- readRDS("outputs/week2/week2_merged_clustered.rds")
seu_B <- readRDS("outputs/week2/week2_integrated_clustered.rds")

has_singler <- requireNamespace("SingleR", quietly = TRUE)
has_celldex <- requireNamespace("celldex", quietly = TRUE)

if (has_singler && has_celldex) {
  library(SingleR)
  library(celldex)
  ref <- celldex::HumanPrimaryCellAtlasData()

  for (nm in c("A", "B")) {
    obj <- if (nm == "A") seu_A else seu_B
    DefaultAssay(obj) <- "RNA"
    dl <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"), error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
    if (all(dl == 0)) {
      obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    }
    mat_test <- tryCatch(GetAssayData(obj, assay = "RNA", layer = "data"), error = function(e) GetAssayData(obj, assay = "RNA", slot = "data"))
    pred <- SingleR(test = mat_test, ref = ref, labels = ref$label.main)
    obj$SingleR_label <- pred$labels[match(colnames(obj), rownames(pred))]

    p_sr <- DimPlot(obj, reduction = "umap", group.by = "SingleR_label", label = TRUE, repel = TRUE) +
      labs(title = sprintf("Task 7.1: SingleR (HPCA) - Dataset %s", nm)) +
      NoLegend()
    ggsave(sprintf("plots/week3/task7_1_singler_umap_%s.png", nm), p_sr, width = 10, height = 7, dpi = 300)

    if (nm == "A") seu_A <- obj else seu_B <- obj
  }

  saveRDS(seu_A, "outputs/week3/week3_A_singler.rds")
  saveRDS(seu_B, "outputs/week3/week3_B_singler.rds")
  cat("SingleR completed for both A and B.\n")
} else {
  cat("SingleR or celldex not installed in this R environment; check conda/Bioconductor packages.\n")
}
