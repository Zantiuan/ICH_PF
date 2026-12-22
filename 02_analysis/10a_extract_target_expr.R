# ============================================================================
# 从 filtered_mat3.rds (16013 基因 x 144724 细胞) 提取 23 个靶点
# 按细胞类型计算平均表达, 保存为小文件供绘图使用
# 内存策略: 加载后立即子集化到 23 个靶点行, 避免大矩阵驻留
# ============================================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Matrix)

dir_res <- "E:/ich_rehab_sc/results"

# 23 个靶点
targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

# 细胞类型注释 (来自 SCENIC activity 结果, 行名=细胞名)
act <- readRDS(file.path(dir_res, "scenic_regulon_activity.rds"))
cell_type_map <- setNames(act$cell_type, rownames(act))
cat("注释细胞数:", length(cell_type_map), "\n")

# 加载表达矩阵
cat("加载 filtered_mat3.rds ...\n")
m <- readRDS("E:/ich_rehab_sc/tmp/filtered_mat3.rds")
cat("矩阵维度:", nrow(m), "基因 x", ncol(m), "细胞\n")

# 立即只提取 23 个靶点行 (稀疏矩阵行子集化, 内存友好)
tgt_mat <- m[targets, , drop = FALSE]
rm(m); gc()
cat("靶点矩阵:", nrow(tgt_mat), "x", ncol(tgt_mat), "\n")

# 验证细胞名与注释一致
common <- intersect(colnames(tgt_mat), names(cell_type_map))
cat("矩阵与注释共有细胞:", length(common), "/", ncol(tgt_mat), "\n")
ct_vec <- cell_type_map[colnames(tgt_mat)]
tgt_mat <- tgt_mat[, common, drop = FALSE]
ct_vec <- ct_vec[common]

# 检查靶点子集数值范围 (仅 23 个基因, 内存开销小)
vals <- tgt_mat@x
cat("数值范围: min=", min(vals), ", max=", max(vals),
    ", 中位数=", round(median(vals), 4), "\n")

# 按细胞类型计算平均表达
cell_types <- unique(ct_vec)
cat("细胞类型:", paste(cell_types, collapse = ", "), "\n")
ct_expr <- sapply(cell_types, function(ct) {
  idx <- which(ct_vec == ct)
  if (length(idx) > 0) rowMeans(tgt_mat[, idx, drop = FALSE]) else rep(NA_real_, nrow(tgt_mat))
})
rownames(ct_expr) <- targets

out <- list(
  gene = rownames(ct_expr),
  cell_type = cell_types,
  mean_expr = as.data.frame(ct_expr)
)
saveRDS(out, file.path(dir_res, "target_mean_expr.rds"))

write.csv(as.data.frame(ct_expr),
          file.path(dir_res, "target_mean_expr.csv"),
          row.names = TRUE)

cat("\n已保存: results/target_mean_expr.rds / .csv\n")
print(round(ct_expr, 3))
cat("\nTask: 144,724 细胞全部靶点平均表达计算完成\n")
