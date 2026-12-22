# ============================================================
# Task #75: Pseudobulk 样本层面检验（技术重复取均值 + fold 底数修正）
#
# 修正：
#  1. 技术重复取均值：72 样本 = 24 生物学单位 × 3 技术重复
#     （6 时间点 × 2 鼠 × 2 脑区 × 3 技术重复），先对 3 个技术重复
#     取均值，再在 24 个生物学单位上做配对 t 检验，消除残存伪重复。
#  2. fold 底数修正：Seurat LogNormalize 输出自然对数，
#     fold = exp(mean_diff)，而非 2^(mean_diff)。
#
# 输出：results/pseudobulk_effect_sizes_avg.csv
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)

dir_res <- "E:/ich_rehab_sc/results"
MIN_N       <- 10    # 生物学单位中 top 细胞类型的最少核数
MIN_SAMPLES <- 8     # 少于该配对数的基因跳过

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_res, "ich_integrated_annotated.rds"))

# ---- 样本归属：细胞ID前缀 → 生物学单位 + 技术重复编号 ----
cids       <- colnames(obj)
sample_tech <- sub("_CELL.*$", "", cids)              # 技术重复层级（72）
bio_unit   <- sub("_[123]$", "", sample_tech)         # 生物学单位（24）
tech_rep   <- sub("^.*_", "", sample_tech)            # 技术重复编号（1/2/3）
cell_type  <- obj$cell_type
stopifnot(length(bio_unit) == ncol(obj), length(cell_type) == ncol(obj))
cat("生物学单位数:", length(unique(bio_unit)), "（技术重复:", length(unique(sample_tech)), "）\n")

# ---- log-normalized 表达层（data）----
data_layer <- GetAssayData(obj, assay = "RNA", layer = "data")
cat("表达层:", nrow(data_layer), "基因 x", ncol(data_layer), "核\n")

# top 细胞类型
top_ct <- read.csv(file.path(dir_res, "permutation_test_topct.csv"))
top_ct <- setNames(top_ct$cell_type, top_ct$gene)
ct_levels <- sort(unique(cell_type))

# ---- 逐基因构建配对观测（技术重复取均值）----
cat("\n构建逐基因配对观测（技术重复取均值）...\n")
eff_rows <- list()
skipped <- character()

for (g in targets) {
  if (!g %in% rownames(data_layer)) { skipped <- c(skipped, paste(g, "不在矩阵中")); next }
  ct_star <- top_ct[[g]]
  if (!ct_star %in% ct_levels) { skipped <- c(skipped, paste(g, ct_star, "命名不符")); next }

  # 生物学单位中 top 细胞类型的核数
  nuc_star <- sapply(unique(bio_unit), function(bu) {
    sum(cell_type[bio_unit == bu] == ct_star)
  })
  bu_use <- names(nuc_star)[nuc_star >= MIN_N]
  n <- length(bu_use)
  if (n < MIN_SAMPLES) {
    skipped <- c(skipped, paste(g, "生物学单位合格", n, "<", MIN_SAMPLES))
    next
  }

  g_expr <- as.numeric(data_layer[g, ])
  diffs <- sapply(bu_use, function(bu) {
    idx_bu <- which(bio_unit == bu)
    # 按技术重复分组
    tech_ids <- tech_rep[idx_bu]
    tech_means_star <- sapply(unique(tech_ids), function(t) {
      idx_t <- idx_bu[tech_ids == t & cell_type[idx_bu] == ct_star]
      if (length(idx_t) == 0) return(NA_real_)
      mean(g_expr[idx_t])
    })
    tech_means_rest <- sapply(unique(tech_ids), function(t) {
      idx_t <- idx_bu[tech_ids == t & cell_type[idx_bu] != ct_star]
      if (length(idx_t) == 0) return(NA_real_)
      mean(g_expr[idx_t])
    })
    if (any(is.na(tech_means_star)) || any(is.na(tech_means_rest))) return(NA_real_)
    mean(tech_means_star) - mean(tech_means_rest)
  })
  diffs <- diffs[!is.na(diffs)]
  if (length(diffs) < 3) {
    skipped <- c(skipped, paste(g, "技术重复均值后样本不足"))
    next
  }

  tt <- t.test(diffs, mu = 0)
  mean_diff <- mean(diffs)
  eff_rows[[length(eff_rows) + 1]] <- data.frame(
    gene = g, top_cell_type = ct_star, n_samples = length(diffs),
    mean_diff = mean_diff,
    ci.low = tt$conf.int[1], ci.high = tt$conf.int[2],
    t = unname(tt$statistic), p.value = tt$p.value,
    stringsAsFactors = FALSE
  )
  cat("基因", g, ": n =", length(diffs), "（生物学单位），mean_diff =", round(mean_diff, 4), "\n")
  rm(g_expr)
}

eff_res <- do.call(rbind, eff_rows)
eff_res$fdr <- p.adjust(eff_res$p.value, method = "BH")
# fold 底数修正：exp（自然对数）
eff_res$fold_exp <- exp(eff_res$mean_diff)
eff_res <- eff_res[order(eff_res$gene), ]
rownames(eff_res) <- NULL

if (length(skipped) > 0) {
  cat("\n跳过的基因:\n"); cat(paste(skipped, collapse = "\n"), "\n")
}

cat("\n=== 配对效应量（技术重复取均值，fold = exp(mean_diff)）===\n")
print(eff_res)
write.csv(eff_res, file.path(dir_res, "pseudobulk_effect_sizes_avg.csv"), row.names = FALSE)

cat("\n=== 汇总 ===\n")
cat("显著 (FDR<0.05):", sum(eff_res$fdr < 0.05), "/", nrow(eff_res), "\n")
cat("配对数范围:", min(eff_res$n_samples), "-", max(eff_res$n_samples), "\n")
cat("fold 范围:", round(min(eff_res$fold_exp), 2), "-", round(max(eff_res$fold_exp), 2), "\n")
cat("Pseudobulk（技术重复取均值）检验完成。\n")
