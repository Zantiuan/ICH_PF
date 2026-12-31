# ============================================================
# Task #57: 时间维度分层分析 —— 把"恢复期"做实
# 计算 23 个紫苏靶基因在 6 个时间点(Naive/D1/D3/D7/D14/D28)的表达动态
# 口径与三重映射一致：log-normalized 表达层 (layer="data")
# 内存友好：对稀疏矩阵按时间点/细胞类型取子集后算均值，避免整体转置
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(dplyr)
library(ggplot2)
library(tidyr)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8","Mapk14",
             "Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1","Hmox1","Hif1a",
             "Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")
targets_in_obj <- intersect(targets, rownames(obj))
cat("靶基因在对象中:", length(targets_in_obj), "/", length(targets), "\n")
if (length(targets_in_obj) < length(targets)) {
  cat("缺失:", paste(setdiff(targets, targets_in_obj), collapse=","), "\n")
}

tp_order <- c("Navie","D1","D3","D7","D14","D28")
# Upstream metadata stores the naive baseline as "Navie"; keep the data key unchanged
# and only relabel the displayed axis to the standard spelling "Naive".
tp_display <- c(Navie = "Naive", D1 = "D1", D3 = "D3", D7 = "D7", D14 = "D14", D28 = "D28")

# 提取 log-normalized 表达（基因 × 细胞 稀疏矩阵），与三重映射 score 同口径
expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[targets_in_obj, ]
cell_ids <- colnames(expr_mat)
tp_vec   <- obj$timepoint[cell_ids]
ct_vec   <- obj$cell_type[cell_ids]
cat("表达矩阵:", nrow(expr_mat), "基因 x", ncol(expr_mat), "细胞\n")

# 辅助：对指定细胞子集计算每基因均值（稀疏矩阵取列子集后转小稠密）
gene_means <- function(cells) {
  if (length(cells) == 0) return(setNames(rep(NA_real_, nrow(expr_mat)), rownames(expr_mat)))
  m <- as.matrix(expr_mat[, cells, drop = FALSE])
  rowMeans(m)
}

# ---- 表1: 每基因 × 时间点 平均表达（全细胞）----
agg_all <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = length(tp_order),
                  dimnames = list(rownames(expr_mat), tp_order))
for (tp in tp_order) {
  cells_tp <- cell_ids[tp_vec == tp]
  cat("时间点", tp, "细胞数:", length(cells_tp), "\n")
  agg_all[, tp] <- gene_means(cells_tp)
}
agg_all_df <- as.data.frame(agg_all)
colnames(agg_all_df) <- tp_order
write.csv(agg_all_df, file.path(dir_out, "target_timepoint_expr_all.csv"), row.names = TRUE)
cat("已写出 target_timepoint_expr_all.csv\n")

# ---- 确定每基因 top 细胞类型（全数据均值）----
ct_list <- unique(ct_vec)
top_ct_map <- data.frame(gene = rownames(expr_mat), top_cell_type = NA_character_,
                         ct_mean = NA_real_)
for (g in rownames(expr_mat)) {
  means_by_ct <- sapply(ct_list, function(ct) {
    cells_ct <- cell_ids[ct_vec == ct]
    m <- as.matrix(expr_mat[g, cells_ct, drop = FALSE])
    mean(m)
  })
  top_ct_map$top_cell_type[top_ct_map$gene == g] <- names(which.max(means_by_ct))
  top_ct_map$ct_mean[top_ct_map$gene == g] <- max(means_by_ct)
}

# ---- 表2: 每基因在其 top 细胞类型 × 时间点 的平均表达 ----
agg_top <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = length(tp_order),
                  dimnames = list(rownames(expr_mat), tp_order))
n_top <- matrix(0L, nrow = nrow(expr_mat), ncol = length(tp_order),
                dimnames = list(rownames(expr_mat), tp_order))
for (g in rownames(expr_mat)) {
  ct_g <- top_ct_map$top_cell_type[top_ct_map$gene == g]
  cells_ct <- cell_ids[ct_vec == ct_g]
  for (tp in tp_order) {
    cells_tp <- intersect(cells_ct, cell_ids[tp_vec == tp])
    if (length(cells_tp) == 0) {
      agg_top[g, tp] <- NA_real_; n_top[g, tp] <- 0L
    } else {
      m <- as.matrix(expr_mat[g, cells_tp, drop = FALSE])
      agg_top[g, tp] <- mean(m)
      n_top[g, tp] <- length(cells_tp)
    }
  }
}
agg_top_df <- as.data.frame(agg_top)
colnames(agg_top_df) <- tp_order
write.csv(agg_top_df, file.path(dir_out, "target_timepoint_expr_topct.csv"), row.names = TRUE)
cat("已写出 target_timepoint_expr_topct.csv\n")

# ---- 趋势：急性期(D1,D3) vs 恢复期(D14,D28) ----
agg_trend <- agg_all_df
agg_trend$acute   <- (agg_all_df$D1 + agg_all_df$D3)/2
agg_trend$repair  <- (agg_all_df$D14 + agg_all_df$D28)/2
agg_trend$repair_minus_acute <- agg_trend$repair - agg_trend$acute
agg_trend$ratio_repair_acute <- agg_trend$repair / agg_trend$acute
agg_trend <- agg_trend[order(agg_trend$repair_minus_acute, decreasing = TRUE), ]
write.csv(agg_trend, file.path(dir_out, "target_timepoint_trend.csv"), row.names = TRUE)

cat("\n=== 恢复期(D14/D28) vs 急性期(D1/D3) 表达变化 Top/Bottom ===\n")
print(head(agg_trend[, c("acute","repair","repair_minus_acute")], 12))
cat("...\n")
print(tail(agg_trend[, c("acute","repair","repair_minus_acute")], 12))

# ---- 图1: 代表基因时间动态折线图（按功能分组）----
gene_groups <- list(
  "Inflammation/Apoptosis" = c("Nfkb1","Ptgs2","Bax","Casp3","Mmp9","Trp53"),
  "Antioxidant/Repair"     = c("Hmox1","Nqo1","Sod1","Sod2","Cat","Gpx1"),
  "Signaling"              = c("Mapk1","Mapk8","Mapk14","Akt1","Mtor","Bcl2"),
  "Vascular/Other"         = c("Hif1a","Vegfa","Pparg","Cdkn1a","Casp8")
)
pdf(file.path(dir_fig, "target_timepoint_dynamics.pdf"), width = 12, height = 8)
for (g in names(gene_groups)) {
  genes_g <- intersect(gene_groups[[g]], rownames(agg_all_df))
  if (length(genes_g) == 0) next
  sub <- agg_all_df[genes_g, , drop = FALSE]
  long <- as.data.frame(sub)
  long$gene <- rownames(long)
  long <- tidyr::pivot_longer(long, cols = tp_order, names_to = "timepoint", values_to = "mean_expr")
  long$timepoint <- factor(long$timepoint, levels = tp_order, labels = tp_display[tp_order])
  p <- ggplot(long, aes(x = timepoint, y = mean_expr, color = gene)) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 1.6) +
    geom_text(aes(label = gene), vjust = -0.6, size = 2.4, show.legend = FALSE) +
    labs(title = g, x = NULL, y = "Mean expression (log-norm)") +
    theme(plot.title = element_text(face = "bold", size = 11))
  print(p)
}
dev.off()
cat("已写出 target_timepoint_dynamics.pdf\n")
cat("\n时间分层分析完成。\n")
