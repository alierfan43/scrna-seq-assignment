library(Seurat)
library(ggplot2)

dir.create("outputs/week3", showWarnings = FALSE, recursive = TRUE)
dir.create("plots/week3", showWarnings = FALSE, recursive = TRUE)

seu <- readRDS("outputs/week3/week3_annotated_final.rds")
DefaultAssay(seu) <- "RNA"

dl <- tryCatch(GetAssayData(seu, assay = "RNA", layer = "data"), error = function(e) GetAssayData(seu, assay = "RNA", slot = "data"))
if (all(dl == 0)) {
  seu <- NormalizeData(seu, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
}

# Task 8.3: DotPlot in CD14 monocytes per sample for ISGs, HLA class II, and cytokines
cd14_sub <- subset(seu, subset = cell_type == "CD14")
Idents(cd14_sub) <- cd14_sub$Sample

wilk_genes <- c(
  "ISG15", "IFI6", "IFI27", "IFITM3", "MX1", "IFI44L",
  "HLA-DRA", "HLA-DRB1", "HLA-DPA1", "HLA-DPB1", "HLA-DQA1", "CD74",
  "TNF", "IL6", "IL1B", "CCL3", "CCL4", "CXCL2", "CXCL8"
)
present_wilk <- intersect(wilk_genes, rownames(cd14_sub))
missing_wilk <- setdiff(wilk_genes, rownames(cd14_sub))
cat("Missing Wilk genes in rownames:", paste(missing_wilk, collapse = ", "), "\n")

p_wilk <- DotPlot(cd14_sub, features = present_wilk) +
  RotatedAxis() +
  labs(title = "Task 8.3: Wilk et al. Signatures in CD14 Monocytes by Sample")
ggsave("plots/week3/task8_3_cd14_wilk_dotplot.png", p_wilk, width = 13, height = 5.5, dpi = 300)

# Task 9: GO_Biological_Process_2021 enrichment on Up and Down DEGs in CD14 monocytes
deg_cd14 <- read.csv("outputs/week3/task8_1_deg_CD14_covid_vs_healthy.csv", stringsAsFactors = FALSE)
up_genes <- deg_cd14$gene[deg_cd14$p_val_adj < 0.05 & deg_cd14$avg_log2FC > 0.25]
dn_genes <- deg_cd14$gene[deg_cd14$p_val_adj < 0.05 & deg_cd14$avg_log2FC < -0.25]

cat("CD14 significant Up genes:", length(up_genes), "| Down genes:", length(dn_genes), "\n")

has_enrichr <- requireNamespace("enrichR", quietly = TRUE)
if (has_enrichr) {
  library(enrichR)
  dbs <- c("GO_Biological_Process_2021")
  tryCatch({
    if (length(up_genes) > 0) {
      res_up <- enrichr(up_genes, dbs)[["GO_Biological_Process_2021"]]
      write.csv(res_up, "outputs/week3/task9_go_up_CD14.csv", row.names = FALSE)
      cat("\n=== Task 9: Top 5 GO_BP (Up in COVID, CD14) ===\n")
      print(head(res_up[, c("Term", "Overlap", "P.value", "Adjusted.P.value")], 5), row.names = FALSE)
    }
    if (length(dn_genes) > 0) {
      res_dn <- enrichr(dn_genes, dbs)[["GO_Biological_Process_2021"]]
      write.csv(res_dn, "outputs/week3/task9_go_down_CD14.csv", row.names = FALSE)
      cat("\n=== Task 9: Top 5 GO_BP (Down in COVID, CD14) ===\n")
      print(head(res_dn[, c("Term", "Overlap", "P.value", "Adjusted.P.value")], 5), row.names = FALSE)
    }
  }, error = function(e) {
    cat("EnrichR query note:", conditionMessage(e), "\n")
  })
} else {
  cat("Package 'enrichR' not installed in this environment.\n")
}

cat("\nCompleted Task 8.3 and Task 9.\n")
