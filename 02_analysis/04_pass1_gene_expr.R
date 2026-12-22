# 第一遍：计算共有基因在全部样本中的表达细胞数，确定精简基因集
library(Matrix)

dir_data <- "E:/WorkBuddy/CSE0000454"
files <- list.files(dir_data, pattern = "_matrix.mtx.gz$", full.names = TRUE)
prefixes <- sort(sub("_matrix.mtx.gz$", "", basename(files)))
cat("样本数:", length(prefixes), "\n")

# 共有基因（出现在全部样本）
gene_samples <- c()
for (p in prefixes) {
  feats <- readLines(gzfile(file.path(dir_data, paste0(p, "_features.tsv.gz")), "rt"))
  gene_samples <- c(gene_samples, feats)
}
gene_count <- table(gene_samples)
common_genes <- sort(names(gene_count)[gene_count == length(prefixes)])
cat("共有基因数:", length(common_genes), "\n")
rm(gene_samples, gene_count)
gc()

# 累计每个共有基因的表达细胞数
gene_cell_count <- integer(length(common_genes))
cat("第一遍：累计基因表达细胞数...\n")
for (i in seq_along(prefixes)) {
  p <- prefixes[i]
  mat <- as(Matrix::readMM(gzfile(file.path(dir_data, paste0(p, "_matrix.mtx.gz")), "rt")), "CsparseMatrix")
  features <- readLines(gzfile(file.path(dir_data, paste0(p, "_features.tsv.gz")), "rt"))
  rownames(mat) <- features
  mat <- mat[common_genes, ]               # 子集到共有基因
  gcc <- rowSums(mat > 0)                  # 每个基因表达的细胞数（基因为行，细胞为列）
  gene_cell_count <- gene_cell_count + as.integer(gcc)
  rm(mat)
  if (i %% 24 == 0) cat("  已处理", i, "/72\n")
}
cat("第一遍完成\n")

# 分布与阈值
cat("基因表达细胞数分布:\n")
print(summary(gene_cell_count))
for (thr in c(5, 10, 15, 20, 30, 50)) {
  cat(sprintf("  阈值>=%d 细胞: 保留 %d 个基因\n", thr, sum(gene_cell_count >= thr)))
}

# 保存精简基因集（阈值>=15）
expressed_genes <- common_genes[gene_cell_count >= 15]
cat("采用阈值>=15, 精简基因数:", length(expressed_genes), "\n")
saveRDS(expressed_genes, file.path("E:/ich_rehab_sc/results", "expressed_genes.rds"))
cat("已保存 expressed_genes.rds\n")
