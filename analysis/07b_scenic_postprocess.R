# ============================================================
# Task #49 后处理：从 AUCell 中间文件提取 regulon 活性矩阵
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(dplyr)
library(SummarizedExperiment)
library(pheatmap)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

# --- 加载 AUCell 结果 ---
cat("加载 AUCell 结果矩阵...\n")
auc_obj <- readRDS("E:/ich_rehab_sc/int/3.4_regulonAUC.Rds")
auc_mat <- assay(auc_obj, "AUC")
cat("AUC 矩阵:", nrow(auc_mat), "regulon x", ncol(auc_mat), "细胞\n")

# --- 解析 regulon 行名，提取 TF 名 ---
# 行名格式: "Klf4_extended (183g)" 或 "Erg (110g)"
raw_names <- rownames(auc_mat)
# 去掉 "(size)" 部分
tf_parts <- sapply(strsplit(raw_names, " \\("), function(x) x[1])
# 去掉 "_extended" 后缀
tf_names <- sub("_extended$", "", tf_parts)
# 去重：如果有 extended 和非 extended 版本，保留非 extended（或取第一个）
# 先统计每个 TF 出现的次数
tf_table <- table(tf_names)
cat("解析出的 TF 数:", length(tf_table), "\n")

# 构建行名 -> TF 映射（保留原始行名用于矩阵行名）
row_tf_map <- setNames(tf_names, raw_names)

# --- 加载 regulon 信息 ---
cat("加载 regulon 信息...\n")
reg_mods <- read.csv(file.path(dir_out, "scenic_regulon_info.csv"), stringsAsFactors = FALSE)
cat("Regulon 数:", nrow(reg_mods), "\n")

# 匹配 AUC 矩阵中的 TF 与 regulon CSV
auc_tfs <- unique(tf_names)
matched_tfs <- intersect(auc_tfs, reg_mods$TF)
cat("匹配到的 TF:", length(matched_tfs), "\n")

# --- 提取活性矩阵并关联细胞类型 ---
cat("提取 regulon 活性矩阵...\n")
# 对齐列名到 obj
common_cols <- intersect(colnames(auc_mat), colnames(obj))

# 保存 regulon × 细胞 格式（纯矩阵，不添加额外列）
act_mat_aligned <- auc_mat[, common_cols, drop = FALSE]
saveRDS(act_mat_aligned, file.path(dir_out, "scenic_regulon_activity_reg_x_cell.rds"))
cat("活性矩阵（regulon x 细胞）已保存:\n", nrow(act_mat_aligned), "regulon x", ncol(act_mat_aligned), "细胞\n")

# 保存 细胞 × regulon 格式（带 cell_type 列）
act_df_t <- as.data.frame(t(auc_mat[, common_cols, drop = FALSE]))
colnames(act_df_t) <- row_tf_map[colnames(act_df_t)]
act_df_t$cell_type <- obj$cell_type[common_cols]
saveRDS(act_df_t, file.path(dir_out, "scenic_regulon_activity.rds"))
cat("活性矩阵（细胞 x regulon，带 cell_type）已保存:\n", nrow(act_df_t), "细胞 x", (ncol(act_df_t) - 1), "regulon\n")

# --- 细胞类型特异 regulon 分析 ---
cat("\n各细胞类型 top 5 regulon:\n")
for (ct in names(table(obj$cell_type))) {
  ct_cols <- common_cols[obj$cell_type[common_cols] == ct]
  if (length(ct_cols) == 0) next
  ct_act <- auc_mat[, ct_cols, drop = FALSE]
  means <- rowMeans(ct_act, na.rm = TRUE)
  top <- names(sort(means, decreasing = TRUE)[1:5])
  cat(sprintf("  %-30s top: %s\n", ct,
              paste(sprintf("%s(%.3f)", row_tf_map[top], means[top]), collapse=", ")))
}

# --- 热图：regulon 活性（按细胞类型排序，子采样细胞控制内存）---
cat("绘制 regulon 活性热图（子采样细胞）...\n")
# 每细胞类型最多取 300 个细胞，控制热图大小
set.seed(42)
max_per_ct <- 300
heatmap_cells <- unlist(lapply(names(table(obj$cell_type[common_cols])), function(ct) {
  ct_cols <- common_cols[obj$cell_type[common_cols] == ct]
  if (length(ct_cols) <= max_per_ct) ct_cols else sample(ct_cols, max_per_ct)
}))
cat("热图细胞数:", length(heatmap_cells), "\n")

act_mat <- auc_mat[, heatmap_cells, drop = FALSE]
# 设置行名为 TF 名（去重）
rownames(act_mat) <- tf_names

# 按细胞类型排序细胞
ord <- order(obj$cell_type[heatmap_cells])
act_mat <- act_mat[, heatmap_cells[ord], drop = FALSE]
cell_labels <- obj$cell_type[heatmap_cells[ord]]

pheatmap(act_mat, show_rownames = TRUE,
         celllabels = data.frame(cell_type = cell_labels),
         main = "Regulon activity by cell type",
         filename = file.path(dir_fig, "scenic_regulon_heatmap.png"),
         width = 14, height = 14)
cat("热图已保存\n")

# --- 各细胞类型 regulon 活性均值矩阵 ---
cat("计算各细胞类型 regulon 活性均值...\n")
reg_ct_means <- sapply(names(table(obj$cell_type)), function(ct) {
  ct_cols <- common_cols[obj$cell_type[common_cols] == ct]
  rowMeans(auc_mat[, ct_cols, drop = FALSE], na.rm = TRUE)
})
# 设置行名
rownames(reg_ct_means) <- tf_names
# 去重行（如果有 extended 和非 extended 同名，取第一个非扩展的）
if (any(duplicated(tf_names))) {
  reg_ct_means <- reg_ct_means[!duplicated(tf_names), ]
}
reg_ct_means_df <- as.data.frame(reg_ct_means)
reg_ct_means_df$regulon <- rownames(reg_ct_means_df)
saveRDS(reg_ct_means_df, file.path(dir_out, "scenic_regulon_ct_activity.rds"))
cat("各细胞类型 regulon 活性矩阵已保存:\n", nrow(reg_ct_means_df), "regulon x", ncol(reg_ct_means_df), "cell types\n")

cat("\n=== Task #49 SCENIC 后处理完成 ===\n")
