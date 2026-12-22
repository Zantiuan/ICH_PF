# ============================================================
# 最终合并：加载6个批次矩阵 → cbind → 基因过滤 → 细胞QC过滤 → Seurat对象 → 归一化 → PCA
# 策略：先在矩阵层面过滤（基因+细胞），缩小矩阵后再创建Seurat对象，避免内存翻倍
# 优化：保存final_mat供后续重试，避免重复批次加载
# ============================================================
library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)

dir_out  <- "E:/ich_rehab_sc/results"
dir_fig  <- "E:/ich_rehab_sc/figures"
dir_tmp  <- "E:/ich_rehab_sc/tmp"

final_mat_path <- file.path(dir_tmp, "final_mat.rds")

# --- 加载或构建最终合并矩阵 ---
if (file.exists(final_mat_path)) {
  cat("检测到已保存的 final_mat，直接加载...\n")
  final_mat <- readRDS(final_mat_path)
  cat("已加载:", nrow(final_mat), "基因 ×", ncol(final_mat), "细胞, nnz:",
      length(final_mat@x), "\n")
} else {
  # 加载批次矩阵（按批次编号排序）
  batch_files <- list.files(dir_tmp, pattern = "^batch_\\d+\\.rds$", full.names = TRUE)
  batch_nums <- as.integer(sub("batch_(\\d+)\\.rds", "\\1", basename(batch_files)))
  batch_files <- batch_files[order(batch_nums)]
  cat("找到", length(batch_files), "个批次文件\n")

  cat("合并所有批次矩阵...\n")
  final_mat <- NULL
  for (bf in batch_files) {
    bm <- readRDS(bf)
    cat("  加载", basename(bf), ":", nrow(bm), "基因 ×", ncol(bm), "细胞, nnz:", length(bm@x), "\n")

    # 过滤空细胞（全零列）
    cell_sums_tmp <- colSums(bm)
    n_empty <- sum(cell_sums_tmp == 0)
    if (n_empty > 0) {
      cat("    过滤", n_empty, "个空细胞\n")
      bm <- bm[, cell_sums_tmp > 0, drop = FALSE]
    }
    rm(cell_sums_tmp)

    if (is.null(final_mat)) {
      final_mat <- bm
    } else {
      final_mat <- cbind(final_mat, bm)
    }
    rm(bm)
    gc()
    cat("  当前总细胞数:", ncol(final_mat), " nnz:", length(final_mat@x), "\n")
  }

  cat("最终合并矩阵:", nrow(final_mat), "基因 ×", ncol(final_mat), "细胞, nnz:",
      length(final_mat@x), "\n")

  # 保存合并矩阵，供后续重试使用
  saveRDS(final_mat, final_mat_path)
  cat("合并矩阵已保存:", final_mat_path, "\n")
}

# --- 步骤1：基因过滤（按总UMI计数）---
cat("基因过滤（总UMI >= 100）...\n")
gene_sums <- rowSums(final_mat)
cat("  基因UMI分布: min=", min(gene_sums), " median=", median(gene_sums),
    " max=", max(gene_sums), "\n")
keep_genes <- gene_sums >= 100
cat("  过滤前基因数:", nrow(final_mat), " 过滤后:", sum(keep_genes), "\n")
final_mat <- final_mat[keep_genes, , drop = FALSE]
rm(gene_sums, keep_genes)
gc()
cat("  基因过滤后矩阵:", nrow(final_mat), "基因 ×", ncol(final_mat), "细胞, nnz:",
    length(final_mat@x), "\n")

# --- 步骤2：细胞QC过滤（在矩阵层面完成，减少Seurat对象创建时的内存）---
cat("细胞QC过滤...\n")
cell_sums <- colSums(final_mat)
cell_features <- colSums(final_mat > 0)
mt_genes <- grep("^MT-", rownames(final_mat), value = TRUE)
cat("  线粒体基因数:", length(mt_genes), "\n")
if (length(mt_genes) > 0) {
  mt_sums <- colSums(final_mat[mt_genes, , drop = FALSE])
} else {
  mt_sums <- rep(0, ncol(final_mat))
  cat("  注意：共有基因集中不含线粒体基因，percent.mt 将全部为0\n")
}
percent_mt <- mt_sums / cell_sums * 100

keep <- cell_sums >= 500 & cell_features >= 200 & percent_mt < 20
cat("  过滤前细胞数:", ncol(final_mat), " 过滤后:", sum(keep), "\n")

# --- 保存QC统计（在删除变量之前）---
qc <- data.frame(
  nCount = cell_sums,
  nFeature = cell_features,
  percent.mt = percent_mt,
  timepoint = sub("_.*$", "", colnames(final_mat)),
  sample = colnames(final_mat),
  rownames = colnames(final_mat)
)
cat("=== 质控统计（全部细胞，过滤前）===\n")
print(summary(qc[, c("nCount", "nFeature", "percent.mt")]))
saveRDS(qc, file.path(dir_out, "qc_stats.rds"))

# --- 质控分布图 ---
p1 <- ggplot(qc, aes(x = log10(nCount), fill = timepoint)) +
  geom_density(alpha = 0.6) + theme_minimal() +
  ggtitle("nCount distribution by timepoint") + xlab("log10 nCount")
p2 <- ggplot(qc, aes(x = log10(nFeature), fill = timepoint)) +
  geom_density(alpha = 0.6) + theme_minimal() +
  ggtitle("nFeature distribution by timepoint") + xlab("log10 nFeature")
p3 <- ggplot(qc, aes(x = percent.mt, fill = timepoint)) +
  geom_density(alpha = 0.6) + theme_minimal() +
  ggtitle("Mitochondrial % distribution") + xlab("percent.mt")
ggsave(file.path(dir_fig, "qc_distribution.png"), plot = p1 + p2 + p3, width = 14, height = 6, dpi = 150)
cat("质控分布图已保存\n")

# --- 过滤矩阵 ---
final_mat <- final_mat[, keep, drop = FALSE]
rm(cell_sums, cell_features, mt_sums, percent_mt, keep)
gc()
cat("QC过滤后矩阵:", nrow(final_mat), "基因 ×", ncol(final_mat), "细胞, nnz:",
    length(final_mat@x), "\n")

# --- 创建 Seurat 对象（矩阵已过滤，内存压力降低）---
cat("创建 Seurat 对象...\n")
obj <- CreateSeuratObject(counts = final_mat, project = "ICH")
rm(final_mat)
gc()
cat("Seurat 对象创建完成, 细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")

# --- 立即保存对象（防止后续步骤失败时丢失）---
saveRDS(obj, file.path(dir_out, "ich_merged_pre_norm.rds"))
cat("中间对象已保存: ich_merged_pre_norm.rds\n")

# --- 提取元数据 ---
obj$sample    <- sub("_.*$", "", colnames(obj))
obj$timepoint <- sub("_.*$", "", obj$sample)
obj$subsample <- sub("^[^_]+_([^_]+)_.*$", "\\1", obj$sample)
obj$replicate <- sub("^[^_]+_[^_]+_([^_]+)$", "\\1", obj$sample)
cat("各时间点细胞数:\n")
print(table(obj$timepoint))

# --- 归一化 + 高变基因 ---
cat("进行归一化...\n")
obj <- NormalizeData(obj, normalization.method = "LogNormalize",
                     scale.factor = 10000, verbose = FALSE)
cat("选择高变基因...\n")
obj <- FindVariableFeatures(obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)

# --- PCA ---
cat("PCA 降维...\n")
obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
obj <- RunPCA(obj, npcs = 30, verbose = FALSE)

# --- 保存对象 ---
saveRDS(obj, file.path(dir_out, "ich_merged_qc.rds"))
cat("对象已保存:", file.path(dir_out, "ich_merged_qc.rds"), "\n")
cat("=== 第一步（合并+质控+归一化）完成 ===\n")
print(obj)
