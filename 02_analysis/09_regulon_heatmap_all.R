# ============================================================
# 全量细胞 regulon 活性热图（144,724 细胞 × 41 regulon）
# 策略：每个细胞类型保存独立 PDF，避免 viewport 冲突和内存溢出
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(SummarizedExperiment)
library(ComplexHeatmap)
library(circlize)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))

cat("加载 AUCell 结果矩阵...\n")
auc_obj <- readRDS("E:/ich_rehab_sc/int/3.4_regulonAUC.Rds")
auc_mat <- assay(auc_obj, "AUC")
cat("AUC 矩阵:", nrow(auc_mat), "regulon x", ncol(auc_mat), "细胞\n")

# 解析 TF 名并去重
raw_names <- rownames(auc_mat)
tf_parts <- sapply(strsplit(raw_names, " \\("), function(x) x[1])
tf_names <- sub("_extended$", "", tf_parts)
rownames(auc_mat) <- tf_names
dup_rows <- duplicated(tf_names)
if (any(dup_rows)) {
  cat("去重:", sum(dup_rows), "个重复\n")
  auc_mat <- auc_mat[!dup_rows, ]
}

# 对齐
common_cols <- intersect(colnames(auc_mat), colnames(obj))
auc_mat <- auc_mat[, common_cols, drop = FALSE]
cell_types <- obj$cell_type[common_cols]
cat("最终:", nrow(auc_mat), "regulon x", ncol(auc_mat), "细胞\n")

ct_colors <- c(
  Astrocytes = "#E41A1C", Endothelial = "#FF7F00",
  Excitatory_Neurons = "#FFED6F", Inhibitory_Neurons = "#377EB8",
  Microglia = "#984EA3", Neurons = "#4DAF4A",
  OPC = "#999999", Oligodendrocytes = "#F781BF",
  SmoothMuscle_Pericyte = "#A65628"
)

# --- 每个细胞类型独立保存 PDF ---
ct_names <- names(table(cell_types))
ct_counts <- table(cell_types)

for (ct in ct_names) {
  cat(sprintf("绘制: %s (%d 细胞)...\n", ct, ct_counts[ct]))
  ct_cols <- common_cols[cell_types == ct]
  ct_mat <- auc_mat[, ct_cols, drop = FALSE]

  col_annot <- HeatmapAnnotation(
    cell_type = rep(ct, ncol(ct_mat)),
    col = list(cell_type = ct_colors[ct])
  )

  # 计算 PDF 宽度（每细胞 0.05 cm，最小 20cm，最大 60cm）
  pdf_width <- max(20, min(60, ct_counts[ct] * 0.05))

  ht <- Heatmap(
    ct_mat,
    name = "AUC",
    column_title = sprintf("%s (n=%d)", ct, ncol(ct_mat)),
    row_title = "Regulon (TF)",
    top_annotation = col_annot,
    show_column_names = FALSE,
    row_names_gp = gpar(fontsize = 8),
    column_title_gp = gpar(fontsize = 11, fontface = "bold"),
    border = FALSE,
    use_raster = TRUE,
    row_names_side = "left"
  )

  pdf_file <- file.path(dir_fig, sprintf("scenic_regulon_heatmap_%s.pdf", ct))
  pdf(pdf_file, width = pdf_width, height = 12)
  draw(ht, heatmap_legend_side = "right")
  dev.off()
  cat(sprintf("  已保存: %s\n", pdf_file))
}

cat("\n各细胞类型热图 PDF 已全部保存\n")

# --- 汇总预览 PNG（每类型 300 细胞）---
cat("生成汇总预览 PNG...\n")
set.seed(42)
max_preview <- 300
preview_cells <- unlist(lapply(ct_names, function(ct) {
  ct_cols <- common_cols[cell_types == ct]
  if (length(ct_cols) <= max_preview) ct_cols else sample(ct_cols, max_preview)
}))
preview_mat <- auc_mat[, preview_cells, drop = FALSE]
preview_ct <- cell_types[preview_cells]

preview_annot <- HeatmapAnnotation(
  cell_type = preview_ct,
  col = list(cell_type = ct_colors)
)

ht_preview <- Heatmap(
  preview_mat,
  name = "AUC",
  column_split = preview_ct,
  column_title = "Cell type (300 cells/type preview)",
  row_title = "Regulon (TF)",
  top_annotation = preview_annot,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 8),
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  border = FALSE,
  column_gap = unit(2, "mm")
)

png_file <- file.path(dir_fig, "scenic_regulon_heatmap_all_cells_preview.png")
png(png_file, width = 16*150, height = 10*150, res = 150)
grid.draw(ht_preview)
dev.off()
cat("预览 PNG 已保存\n")

cat("\n=== 全量 regulon 热图完成 ===\n")
