library(CellChat)

cc_h_lifted <- readRDS("outputs/week4/cellchat_healthy.rds")
cc_c_lifted <- readRDS("outputs/week4/cellchat_covid.rds")

all_levels <- union(levels(cc_h_lifted@idents), levels(cc_c_lifted@idents))
cc_h_lifted <- liftCellChat(cc_h_lifted, group.new = all_levels)
cc_c_lifted <- liftCellChat(cc_c_lifted, group.new = all_levels)

pw_cov <- cc_c_lifted@netP$pathways
pw_hea <- cc_h_lifted@netP$pathways

cat("COVID pathways matching MHC:", paste(grep("MHC", pw_cov, value = TRUE, ignore.case = TRUE), collapse = ", "), "\n")
cat("Healthy pathways matching MHC:", paste(grep("MHC", pw_hea, value = TRUE, ignore.case = TRUE), collapse = ", "), "\n")

mhc_targets <- unique(c(
  grep("MHC", pw_cov, value = TRUE, ignore.case = TRUE),
  grep("MHC", pw_hea, value = TRUE, ignore.case = TRUE)
))

for (pw in mhc_targets) {
  cat("\n--- Pathway:", pw, "---\n")
  df_c <- tryCatch(subsetCommunication(cc_c_lifted, signaling = pw), error = function(e) NULL)
  df_h <- tryCatch(subsetCommunication(cc_h_lifted, signaling = pw), error = function(e) NULL)
  if (!is.null(df_c) && nrow(df_c) > 0) {
    write.csv(df_c, sprintf("outputs/week4/task11_3_%s_covid.csv", pw), row.names = FALSE)
    cat("COVID rows:", nrow(df_c), "| Sources:", paste(unique(df_c$source), collapse = ", "),
        "| Targets:", paste(unique(df_c$target), collapse = ", "), "\n")
    print(head(unique(df_c[, c("source", "target", "ligand", "receptor", "prob")]), 10), row.names = FALSE)
  } else {
    cat("COVID rows: 0\n")
  }
  if (!is.null(df_h) && nrow(df_h) > 0) {
    write.csv(df_h, sprintf("outputs/week4/task11_3_%s_healthy.csv", pw), row.names = FALSE)
    cat("Healthy rows:", nrow(df_h), "| Sources:", paste(unique(df_h$source), collapse = ", "),
        "| Targets:", paste(unique(df_h$target), collapse = ", "), "\n")
    print(head(unique(df_h[, c("source", "target", "ligand", "receptor", "prob")]), 10), row.names = FALSE)
  } else {
    cat("Healthy rows: 0\n")
  }
}

cat("\n=== Top pathways in COVID vs Healthy (from rankNet CSV) ===\n")
rn <- read.csv("outputs/week4/task11_3_ranknet_pathways.csv", stringsAsFactors = FALSE)
print(head(rn, 20), row.names = FALSE)
