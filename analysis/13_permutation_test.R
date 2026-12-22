# ============================================================
# Task #60: 置换检验 —— 为靶基因细胞类型特异性提供统计显著性
# 对 23 靶基因 × 9 细胞类型，用置换检验(1000次)计算经验P值、
# 富集倍数，并对 top 细胞类型的 P 值做 BH-FDR 校正
# 解决审稿人指出的"零统计检验"问题
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(dplyr)

dir_out <- "E:/ich_rehab_sc/results"

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8","Mapk14",
             "Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1","Hmox1","Hif1a",
             "Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))

# 提取 23 靶基因 log-normalized 表达 + 细胞类型标签
expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[targets, ]
cell_ids <- colnames(expr_mat)
ct_vec <- obj$cell_type[cell_ids]
cat("表达矩阵:", nrow(expr_mat), "基因 x", ncol(expr_mat), "细胞\n")

cell_types <- sort(unique(ct_vec))
cat("细胞类型数:", length(cell_types), "\n")

# 构造细胞类型指示矩阵：每列一个细胞类型，值=1/该类细胞数
ct_ind <- sapply(cell_types, function(ct) {
  as.numeric(ct_vec == ct) / sum(ct_vec == ct)
})
cat("指示矩阵:", nrow(ct_ind), "细胞 x", ncol(ct_ind), "细胞类型\n")

B <- 1000  # 置换次数
set.seed(42)

results <- list()
for (g in rownames(expr_mat)) {
  expr <- as.numeric(expr_mat[g, ])
  # 实际每个细胞类型均值（ct_ind_t 为 9×144724）
  actual <- as.numeric(t(ct_ind) %*% expr)
  # 置换零分布
  null_means <- matrix(NA_real_, nrow = B, ncol = length(cell_types))
  for (b in 1:B) {
    perm_expr <- sample(expr)
    null_means[b, ] <- as.numeric(t(ct_ind) %*% perm_expr)
  }
  # 对每个细胞类型计算 P 值与富集倍数
  for (j in 1:length(cell_types)) {
    p_val <- (sum(null_means[, j] >= actual[j]) + 1) / (B + 1)
    fold <- actual[j] / (mean(null_means[, j]) + 1e-9)
    results[[length(results) + 1]] <- data.frame(
      gene = g, cell_type = cell_types[j],
      actual_mean = actual[j], null_mean = mean(null_means[, j]),
      fold_enrichment = fold, p_value = p_val,
      stringsAsFactors = FALSE
    )
  }
  cat("基因", g, "完成 (", length(cell_types), "细胞类型 x", B, "置换 )\n")
  rm(expr, null_means)
}

all_res <- do.call(rbind, results)
write.csv(all_res, file.path(dir_out, "permutation_test_all.csv"), row.names = FALSE)
cat("已写出 permutation_test_all.csv:", nrow(all_res), "行\n")

# 提取每个基因的 top 细胞类型（实际均值最高）
top_rows <- all_res %>%
  group_by(gene) %>%
  arrange(desc(actual_mean)) %>%
  slice(1) %>%
  ungroup()

# BH-FDR 校正
top_rows <- top_rows %>%
  mutate(p_fdr = p.adjust(p_value, method = "BH"))

top_rows <- top_rows[order(top_rows$gene), ]
write.csv(top_rows, file.path(dir_out, "permutation_test_topct.csv"), row.names = FALSE)

cat("\n已写出 permutation_test_topct.csv（top 细胞类型 + FDR）\n")
cat("=== 23 靶基因 top 细胞类型置换检验结果 ===\n")
print(top_rows[, c("gene","cell_type","actual_mean","fold_enrichment","p_value","p_fdr")])

cat("\n置换检验完成。\n")
