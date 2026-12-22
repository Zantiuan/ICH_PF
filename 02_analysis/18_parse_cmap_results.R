#!/usr/bin/env Rscript
# 18_parse_cmap_results.R —— 解析 CMap 连通性结果（pert_id_summary.gct / pert_id_cell.gct）
base <- "E:/ich_rehab_sc"
res_dir <- file.path(base, "results")
dir.create(res_dir, showWarnings = FALSE, recursive = TRUE)
arfs_dir <- file.path(base,
  "tmp_cmap/unpack/my_analysis.sig_gutc_tool.6b290d7c5835a00014620d0b/arfs/PERILLA_23_TARGETS")

# pert_id_summary.gct：跨细胞系汇总 tau（8798 扰动）
df <- read.delim(file.path(arfs_dir, "pert_id_summary.gct"), skip = 2, header = TRUE,
                 sep = "\t", stringsAsFactors = FALSE)
colnames(df) <- c("pert_id", "tau")
df$tau <- as.numeric(df$tau)
df <- df[order(df$tau, decreasing = TRUE), ]
df$rank <- seq_len(nrow(df))
rownames(df) <- NULL
write.csv(df, file.path(res_dir, "cmap_pert_tau_all.csv"), row.names = FALSE)
cat(sprintf("pert_id_summary.gct：%d 个扰动，tau 范围 [%.1f, %.1f]\n",
            nrow(df), min(df$tau), max(df$tau)))

# pert_id_cell.gct：逐细胞系 tau（73309 行）
dfc <- read.delim(file.path(arfs_dir, "pert_id_cell.gct"), skip = 2, header = TRUE,
                  sep = "\t", stringsAsFactors = FALSE)
colnames(dfc) <- c("pert_id_cell", "tau")
dfc$tau <- as.numeric(dfc$tau)
write.csv(dfc, file.path(res_dir, "cmap_pert_cell_tau_all.csv"), row.names = FALSE)
cat(sprintf("pert_id_cell.gct：%d 行（逐细胞系）\n", nrow(dfc)))
cat("完成。\n")
