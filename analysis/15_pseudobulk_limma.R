# ============================================================
# Task #64: Pseudobulk 样本层面检验（回应审稿断点 2：置换检验伪重复）
#
# 设计（基于探针结果修正）：
#  - 样本归属 = 细胞ID前缀（metadata sample 列实为时间点，不可用）
#  - 无样本拥有全部 9 类细胞 >=15 核，完整配对设计不可行
#  - 按基因配对设计：对每个基因，取其 top 细胞类型核数 >= MIN_N
#    的样本，样本内将 top 细胞类型 pseudobulk 与其余核 pseudobulk 配对
#  - 统计单位 = 样本；23 个基因的观测合并为一个矩阵，一次 voom 拟合
#    全局均值-方差趋势；设计 ~ 0 + gene_cond + pair_id（配对区组）
#  - 对比：每个基因在其区组内 ctstar - rest
#  - 输出：logFC、95% CI、t、P、BH-FDR + 可解释效应量（log-normalized
#    配对差值 mean ± 95% CI，配对 t 检验）
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(limma)
library(Matrix)
library(dplyr)

dir_res <- "E:/ich_rehab_sc/results"
MIN_N  <- 10        # top 细胞类型在单个样本中的最少核数
MIN_SAMPLES <- 8    # 少于该配对数的基因跳过

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_res, "ich_integrated_annotated.rds"))

# ---- 样本归属：细胞ID前缀 ----
cids    <- colnames(obj)
sample_s <- sub("_CELL.*$", "", cids)
cell_type <- obj$cell_type
stopifnot(length(sample_s) == ncol(obj), length(cell_type) == ncol(obj))
cat("样本数:", length(unique(sample_s)), "\n")

# ---- counts 层验证（确认为原始计数）----
cnt <- obj[["RNA"]]@layers$counts
chk <- as.numeric(cnt[1:500, 1:500]@x)
cat("counts 抽样: min", min(chk), " median", median(chk),
    " max", max(chk), "（整数性:", all(chk == floor(chk)), "）\n")

# ---- 构建 (样本 × 细胞类型) 分组 ----
grp_lab <- paste(sample_s, cell_type, sep = "\t")
grp_tab <- table(grp_lab)
cat("非空分组数:", length(grp_tab), "\n")
ct_levels <- sort(unique(cell_type))

grp_names <- names(grp_tab)
K <- length(grp_names)
grp_idx <- match(grp_lab, grp_names)
G <- sparseMatrix(i = which(grp_idx > 0), j = grp_idx[grp_idx > 0],
                  x = 1, dims = c(ncol(obj), K),
                  dimnames = list(NULL, grp_names))
cat("构建 pseudobulk 计数矩阵（稀疏矩阵乘法）...\n")
PB <- as(cnt %*% G, "dgeMatrix")
rm(cnt, G); gc()
cat("PB 矩阵:", nrow(PB), "基因 x", K, "组\n")
rownames(PB) <- rownames(obj)

# 每组核数（grp_lab 逐核计数）
grp_nuc <- as.numeric(table(grp_lab)[grp_names])

# 拆分组信息
grp_sample <- sapply(strsplit(grp_names, "\t"), `[`, 1)
grp_ct     <- sapply(strsplit(grp_names, "\t"), `[`, 2)

# top 细胞类型（来自核层面置换检验）
top_ct <- read.csv(file.path(dir_res, "permutation_test_topct.csv"))
top_ct <- setNames(top_ct$cell_type, top_ct$gene)

# ---- 第一步：逐基因构建配对观测（向量收集，避免矩阵对齐问题）----
cat("\n构建逐基因配对观测...\n")
obs_gene <- character(); obs_cond <- character()
obs_sample <- character(); obs_value <- numeric()
pair_samples <- list()   # 每基因使用的样本（供效应量计算）
n_ct_total  <- integer()  # 每基因 ct* 组总数（不限核数）
skipped <- character()

for (g in targets) {
  if (!g %in% rownames(PB)) { skipped <- c(skipped, paste(g, "不在矩阵中")); next }
  ct_star <- top_ct[[g]]
  if (!ct_star %in% ct_levels) { skipped <- c(skipped, paste(g, ct_star, "命名不符")); next }

  sel_star <- which(grp_ct == ct_star & grp_nuc >= MIN_N)
  n_star_total <- sum(grp_ct == ct_star)
  n <- length(sel_star)
  if (n < MIN_SAMPLES) {
    skipped <- c(skipped, paste(g, "ct*合格样本", n, "<", MIN_SAMPLES))
    next
  }
  samples_use <- grp_sample[sel_star]

  # 其余核：每个样本汇总其所有非 ct* 组的 pseudobulk 计数
  rest_vals <- sapply(samples_use, function(s) {
    idx_r <- which(grp_sample == s & grp_ct != ct_star)
    if (length(idx_r) == 0) return(NA_real_)
    sum(PB[g, idx_r])
  })
  if (any(is.na(rest_vals))) {
    skipped <- c(skipped, paste(g, "样本无其余核"))
    next
  }

  obs_gene   <- c(obs_gene,   rep(g, 2 * n))
  obs_cond   <- c(obs_cond,   rep(c("ctstar", "rest"), each = n))
  obs_sample <- c(obs_sample, rep(samples_use, 2))
  obs_value  <- c(obs_value,  as.numeric(PB[g, sel_star]), rest_vals)

  pair_samples[[g]] <- samples_use
  n_ct_total[g] <- n_star_total
  cat("基因", g, ": n =", n, "（ct* 组总数", n_star_total, "）\n")
}

if (length(obs_value) == 0) stop("无基因通过配对设计，请检查 MIN_N / MIN_SAMPLES")
if (length(skipped) > 0) {
  cat("\n跳过的基因:\n"); cat(paste(skipped, collapse = "\n"), "\n")
}

genes_used <- unique(obs_gene)
n_obs <- length(obs_value)

# ---- 第二步：合并矩阵（基因 × 观测）+ 一次 voom（全局均值-方差趋势）----
all_mat <- matrix(0, nrow = length(genes_used), ncol = n_obs)
all_mat[match(obs_gene, genes_used), seq_len(n_obs)] <- obs_value
rownames(all_mat) <- genes_used
cat("\n合并矩阵:", nrow(all_mat), "基因 x", n_obs, "观测\n")

gc_levels  <- sort(unique(paste(obs_gene, obs_cond,   sep = "__")))
pair_levels <- sort(unique(paste(obs_gene, obs_sample, sep = "__")))
pair_ind <- sparseMatrix(i = seq_len(n_obs),
                         j = match(paste(obs_gene, obs_sample, sep = "__"), pair_levels),
                         x = 1, dims = c(n_obs, length(pair_levels)))
colnames(pair_ind) <- pair_levels
# 每基因一个 ctstar 指示列（1=ctstar, 0=rest）：配对设计满秩，系数即 ctstar-vs-rest 效应
ct_ind <- sparseMatrix(i = which(obs_cond == "ctstar"),
                       j = match(obs_gene[obs_cond == "ctstar"], genes_used),
                       x = 1, dims = c(n_obs, length(genes_used)))
colnames(ct_ind) <- paste0(genes_used, "__is_ctstar")
design <- as.matrix(cbind(pair_ind, ct_ind))
cat("设计矩阵:", nrow(design), "观测 x", ncol(design), "列\n")

v <- voom(all_mat, design, plot = FALSE)

# 系数即逐基因 ctstar-vs-rest 对比（无需 contrasts.fit）
fit <- lmFit(v)
efit <- eBayes(fit)
# eBayes 系数矩阵为 基因 × 系数；提取每基因的 ctstar 指示列系数（匹配元素）
ct_cols <- grep("__is_ctstar$", colnames(efit$coefficients), value = TRUE)
co_mat <- efit$coefficients[, ct_cols, drop = FALSE]
t_mat  <- efit$t[, ct_cols, drop = FALSE]
p_mat  <- efit$p.value[, ct_cols, drop = FALSE]
df0 <- nrow(design) - ncol(design)  # 残差自由度 = 观测数 - 参数数
logFC <- sapply(genes_used, function(g)
  co_mat[match(g, rownames(co_mat)), match(paste0(g, "__is_ctstar"), colnames(co_mat))])
tst   <- sapply(genes_used, function(g)
  t_mat[match(g, rownames(t_mat)), match(paste0(g, "__is_ctstar"), colnames(t_mat))])
pv    <- sapply(genes_used, function(g)
  p_mat[match(g, rownames(p_mat)), match(paste0(g, "__is_ctstar"), colnames(p_mat))])
se <- logFC / tst
limma_res <- data.frame(
  gene = genes_used,
  logFC = logFC,
  ci.low = logFC - qt(0.975, df0) * se,
  ci.high = logFC + qt(0.975, df0) * se,
  t = tst,
  p.value = pv,
  stringsAsFactors = FALSE
)
limma_res$fdr <- p.adjust(limma_res$p.value, method = "BH")
limma_res$n_samples <- sapply(genes_used, function(g) length(pair_samples[[g]]))
limma_res$n_ct_groups_total <- n_ct_total[genes_used]
limma_res <- limma_res[order(limma_res$gene), ]
rownames(limma_res) <- NULL

# ---- 第三步：可解释效应量（log-normalized 配对差值，配对 t 检验）----
cat("\n计算可解释效应量...\n")
data_layer <- GetAssayData(obj, assay = "RNA", layer = "data")
eff_rows <- list()
for (g in genes_used) {
  ct_star <- top_ct[[g]]
  samples_use <- pair_samples[[g]]
  g_expr <- as.numeric(data_layer[g, ])
  diffs <- sapply(samples_use, function(s) {
    idx_s <- which(sample_s == s)
    idx_star <- idx_s[cell_type[idx_s] == ct_star]
    idx_rest <- idx_s[cell_type[idx_s] != ct_star]
    if (length(idx_star) == 0 || length(idx_rest) == 0) return(NA_real_)
    mean(g_expr[idx_star]) - mean(g_expr[idx_rest])
  })
  diffs <- diffs[!is.na(diffs)]
  if (length(diffs) < 3) next
  tt <- t.test(diffs, mu = 0)
  eff_rows[[length(eff_rows) + 1]] <- data.frame(
    gene = g, top_cell_type = ct_star, n_samples = length(diffs),
    mean_diff = mean(diffs),
    ci.low = tt$conf.int[1], ci.high = tt$conf.int[2],
    t = unname(tt$statistic), p.value = tt$p.value,
    stringsAsFactors = FALSE
  )
  rm(g_expr)
}
eff_res <- do.call(rbind, eff_rows)
eff_res$fdr <- p.adjust(eff_res$p.value, method = "BH")
eff_res <- eff_res[order(eff_res$gene), ]
rownames(eff_res) <- NULL
rm(data_layer); gc()

cat("\n=== limma-voom 样本层面检验结果 ===\n")
print(limma_res)
write.csv(limma_res, file.path(dir_res, "pseudobulk_limma_results.csv"), row.names = FALSE)

cat("\n=== 配对效应量（log-normalized 差值）===\n")
print(eff_res)
write.csv(eff_res, file.path(dir_res, "pseudobulk_effect_sizes.csv"), row.names = FALSE)

cat("\n=== 汇总 ===\n")
cat("MIN_N:", MIN_N, " MIN_SAMPLES:", MIN_SAMPLES, "\n")
cat("limma-voom 显著 (FDR<0.05):", sum(limma_res$fdr < 0.05), "/", nrow(limma_res), "\n")
cat("配对 t 显著 (FDR<0.05):", sum(eff_res$fdr < 0.05), "/", nrow(eff_res), "\n")
cat("配对数范围:", min(limma_res$n_samples), "-", max(limma_res$n_samples), "\n")
cat("Pseudobulk 检验完成。\n")
