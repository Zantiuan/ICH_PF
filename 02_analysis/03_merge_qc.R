# ============================================================
# 第一步：读取合并 72 个样本 + 质控 + 归一化 + 高变基因 + PCA
# 数据源：E:/WorkBuddy/CSE0000454 下 DNBC4tools 三件套
# 策略：分批 cbind 构建合并稀疏矩阵，避免 Seurat 逐样本 merge 的内存峰值
# 内存优化：预筛共有基因 + 分批(12样本/批) cbind + gc() 释放
# ============================================================
library(Seurat)
library(Matrix)
library(ggplot2)
library(patchwork)
library(dplyr)

dir_data <- "E:/WorkBuddy/CSE0000454"
dir_out  <- "E:/ich_rehab_sc/results"
dir_fig  <- "E:/ich_rehab_sc/figures"
dir_tmp  <- "E:/ich_rehab_sc/tmp"
dir.create(dir_out, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_fig, showWarnings = FALSE, recursive = TRUE)
dir.create(dir_tmp, showWarnings = FALSE, recursive = TRUE)

# --- 获取并排序 72 个样本前缀 ---
files <- list.files(dir_data, pattern = "_matrix.mtx.gz$", full.names = TRUE)
prefixes <- sort(sub("_matrix.mtx.gz$", "", basename(files)))
cat("检测到样本数:", length(prefixes), "\n")

# --- 步骤0：计算全部样本共有基因（内存优化关键）---
cat("计算共有基因（出现在全部样本中的基因）...\n")
gene_samples <- c()
for (p in prefixes) {
  feats <- readLines(gzfile(file.path(dir_data, paste0(p, "_features.tsv.gz")), "rt"))
  gene_samples <- c(gene_samples, feats)
}
gene_count <- table(gene_samples)
common_genes <- sort(names(gene_count)[gene_count == length(prefixes)])
cat("并集基因数:", length(unique(gene_samples)), " 共有基因数:", length(common_genes), "\n")
rm(gene_samples, gene_count)
gc()

# 保存共有基因供后续使用
saveRDS(common_genes, file.path(dir_out, "common_genes.rds"))

# --- 读取单个样本并子集到共有基因 ---
read_sample <- function(p) {
  mat <- Matrix::readMM(gzfile(file.path(dir_data, paste0(p, "_matrix.mtx.gz")), "rt"))
  features <- readLines(gzfile(file.path(dir_data, paste0(p, "_features.tsv.gz")), "rt"))
  barcodes <- readLines(gzfile(file.path(dir_data, paste0(p, "_barcodes.tsv.gz")), "rt"))
  rownames(mat) <- features
  colnames(mat) <- paste(p, barcodes, sep = "_")  # 唯一细胞ID
  mat <- mat[common_genes, ]                       # 子集到共有基因
  as(mat, "dgCMatrix")
}

# --- 分批 cbind：每批 12 个样本 ---
batch_size <- 12
n_batches <- ceiling(length(prefixes) / batch_size)
cat("分批 cbind:", n_batches, "批, 每批", batch_size, "个样本\n")

for (b in 1:n_batches) {
  batch_prefixes <- prefixes[((b-1)*batch_size + 1) : min(b*batch_size, length(prefixes))]
  cat(sprintf("--- 批次 %d/%d (样本 %d-%d) ---\n", b, n_batches,
              (b-1)*batch_size + 1, b*batch_size))

  # 构建当前批次的合并矩阵
  batch_mat <- NULL
  for (j in seq_along(batch_prefixes)) {
    p <- batch_prefixes[j]
    so <- read_sample(p)
    if (is.null(batch_mat)) {
      batch_mat <- so
    } else {
      batch_mat <- cbind(batch_mat, so)
    }
    rm(so)
    if (j %% 4 == 0) cat("    批次内已合并", j, "/", length(batch_prefixes), "\n")
  }
  cat("    批次矩阵:", nrow(batch_mat), "基因 ×", ncol(batch_mat), "细胞, nnz:",
      length(batch_mat@x), "\n")

  # 保存批次矩阵
  saveRDS(batch_mat, file.path(dir_tmp, paste0("batch_", b, ".rds")))
  rm(batch_mat)
  gc()
  cat("    批次", b, "完成，已保存并释放内存\n")
}

# --- 合并所有批次矩阵 ---
cat("合并所有批次矩阵...\n")
batch_files <- list.files(dir_tmp, pattern = "^batch_\\d+\\.rds$", full.names = TRUE)
batch_files <- sort(batch_files, key = function(x) as.integer(sub("batch_(\\d+)\\.rds", "\\1", basename(x))))
cat("找到", length(batch_files), "个批次文件\n")

final_mat <- NULL
for (bf in batch_files) {
  bm <- readRDS(bf)
  if (is.null(final_mat)) {
    final_mat <- bm
  } else {
    final_mat <- cbind(final_mat, bm)
  }
  rm(bm)
  gc()
  cat("  已合并批次:", basename(bf), " 当前总细胞数:", ncol(final_mat), "\n")
}

cat("最终合并矩阵:", nrow(final_mat), "基因 ×", ncol(final_mat), "细胞, nnz:",
    length(final_mat@x), "\n")

# --- 创建 Seurat 对象 ---
cat("创建 Seurat 对象...\n")
obj <- CreateSeuratObject(counts = final_mat, project = "ICH")
rm(final_mat)
gc()
cat("Seurat 对象创建完成, 细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")

# --- 提取元数据 ---
obj$sample    <- sub("_.*$", "", colnames(obj))
obj$timepoint <- sub("_.*$", "", obj$sample)
obj$subsample <- sub("^[^_]+_([^_]+)_.*$", "\\1", obj$sample)
obj$replicate <- sub("^[^_]+_[^_]+_([^_]+)$", "\\1", obj$sample)
cat("各时间点细胞数:\n")
print(table(obj$timepoint))

# --- 质控：线粒体比例 ---
mt_genes <- grep("^MT-", rownames(obj), value = TRUE)
cat("线粒体基因数:", length(mt_genes), "\n")
obj[["percent.mt"]] <- Matrix::colSums(obj$counts[mt_genes, , drop = FALSE]) /
                      Matrix::colSums(obj$counts) * 100

# --- 质控统计 ---
qc <- data.frame(
  nCount = Matrix::colSums(obj$counts),
  nFeature = Matrix::colSums(Matrix::colSums(obj$counts) > 0),
  percent.mt = obj$percent.mt,
  timepoint = obj$timepoint,
  sample = obj$sample,
  rownames = colnames(obj)
)
qc_summary <- qc %>% summarise(
  nCount_min = min(nCount), nCount_median = median(nCount), nCount_max = max(nCount),
  nFeature_min = min(nFeature), nFeature_median = median(nFeature),
  mt_median = median(percent.mt), mt_max = max(percent.mt)
)
cat("=== 质控统计（全部细胞）===\n")
print(qc_summary)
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

# --- 细胞过滤（snRNA-seq 保守阈值）---
keep <- Matrix::colSums(obj$counts) >= 500 &
        Matrix::colSums(Matrix::colSums(obj$counts) > 0) >= 200 &
        obj$percent.mt < 20
cat("过滤前细胞数:", ncol(obj), " 过滤后:", sum(keep), "\n")
obj <- subset(obj, subset = keep)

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
