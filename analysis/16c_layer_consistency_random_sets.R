# ============================================================
# Task #65 (步骤B): 层间一致性 —— 随机基因集置换检验（修正版）
#
# 修正说明：原 16_layer_consistency_perm.R 在同一组基因内部打乱标签，
#   而 conc/purity 只依赖标签多重集，与基因-标签对应关系无关，
#   导致零分布 sd=0、P=1（数学退化）。
#
# 修正设计：随机基因集置换检验。
#   - 宇宙：全转录组每个基因已分配细胞类型标签(layer_universe_celltype)
#     与模块标签(layer_universe_module)。
#   - 对每个成分的靶基因集（n_c 个基因），观测其标签集中度：
#       conc   = max(table(标签))/n_c      （top 实体占比）
#       purity = sum((table/n_c)^2)        （纯度）
#   - 零分布：从宇宙中无放回随机抽取 n_c 个基因，重算 conc/purity，
#     重复 B 次。随机基因集的标签分布反映"无成分特异性时"的基线集中度。
#   - 检验：观测集中度 vs 零分布，经验 P 值 + 富集倍数。
#   - 若观测显著高于随机期望，说明成分靶基因向特定细胞类型/模块的
#     收敛非平凡，回应审稿断点 1（三层映射不独立/收敛平凡）。
#
# 输出：
#   results/layer_consistency_random_set_summary.csv
#   results/layer_consistency_random_set_per_component.csv
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(dplyr)

dir_res <- "E:/ich_rehab_sc/results"
B <- 10000
set.seed(42)

# ---- 读取宇宙与三层映射 ----
gene_ct  <- readRDS(file.path(dir_res, "layer_universe_celltype.rds"))
gene_mod <- readRDS(file.path(dir_res, "layer_universe_module.rds"))
triple   <- read.csv(file.path(dir_res, "perilla_triple_mapping.csv"),
                     stringsAsFactors = FALSE)

cat("细胞类型宇宙基因数:", length(gene_ct), "\n")
cat("模块宇宙基因数:", length(gene_mod), "\n")

layer1 <- distinct(triple[, c("component", "target_gene")])
components <- sort(unique(layer1$component))
comp_genes <- split(layer1$target_gene, layer1$component)
K <- length(components)
cat("成分数:", K, "\n")
for (c in components) cat(sprintf("  %s: %d 靶基因\n", c, length(comp_genes[[c]])))

# 宇宙基因名向量（用于随机抽样）
universe_ct  <- names(gene_ct)
universe_mod <- names(gene_mod)

# ---- 观测集中度 ----
obs_conc_ct  <- numeric(K); obs_purity_ct  <- numeric(K)
obs_conc_mod <- numeric(K); obs_purity_mod <- numeric(K)
for (j in seq_len(K)) {
  g <- comp_genes[[components[j]]]
  tc <- table(gene_ct[g]); tm <- table(gene_mod[g]); n <- length(g)
  obs_conc_ct[j]  <- max(tc) / n
  obs_purity_ct[j] <- sum((tc / n)^2)
  obs_conc_mod[j] <- max(tm) / n
  obs_purity_mod[j] <- sum((tm / n)^2)
}
obs_conc_ct_mean  <- mean(obs_conc_ct)
obs_purity_ct_mean <- mean(obs_purity_ct)
obs_conc_mod_mean <- mean(obs_conc_mod)
obs_purity_mod_mean <- mean(obs_purity_mod)

cat("\n=== 观测集中度（逐成分）===\n")
for (j in seq_len(K)) {
  cat(sprintf("  %-18s ct: conc %.3f purity %.3f | mod: conc %.3f purity %.3f\n",
              components[j], obs_conc_ct[j], obs_purity_ct[j],
              obs_conc_mod[j], obs_purity_mod[j]))
}
cat(sprintf("\n全局均值: ct conc %.3f ct purity %.3f | mod conc %.3f mod purity %.3f\n",
            obs_conc_ct_mean, obs_purity_ct_mean, obs_conc_mod_mean, obs_purity_mod_mean))

# ---- 随机基因集置换（逐成分 × 逐层）----
cat("\n置换检验（B =", B, "，随机基因集）...\n")
null_conc_ct  <- matrix(NA_real_, B, K)
null_purity_ct <- matrix(NA_real_, B, K)
null_conc_mod <- matrix(NA_real_, B, K)
null_purity_mod <- matrix(NA_real_, B, K)

for (j in seq_len(K)) {
  c <- components[j]; n <- length(comp_genes[[c]])
  for (b in 1:B) {
    # 细胞类型层：从宇宙随机抽 n 个基因
    rset_ct <- sample(universe_ct, n, replace = FALSE)
    tc <- table(gene_ct[rset_ct])
    null_conc_ct[b, j]   <- max(tc) / n
    null_purity_ct[b, j] <- sum((tc / n)^2)
    # 模块层
    rset_mod <- sample(universe_mod, n, replace = FALSE)
    tm <- table(gene_mod[rset_mod])
    null_conc_mod[b, j]   <- max(tm) / n
    null_purity_mod[b, j] <- sum((tm / n)^2)
  }
  cat(sprintf("  成分 %s (n=%d) 置换完成\n", c, n))
}

# ---- 全局零分布（每次置换跨成分平均，长度 B）----
# 注意：rowMeans 对 B×K 矩阵逐置换取跨成分均值，得到 B 长度的全局零分布；
#       不能用 colMeans（那是每成分跨置换均值，长度 K，仅 5 次比较，统计无效）
null_conc_ct_global  <- rowMeans(null_conc_ct)
null_purity_ct_global <- rowMeans(null_purity_ct)
null_conc_mod_global <- rowMeans(null_conc_mod)
null_purity_mod_global <- rowMeans(null_purity_mod)

p_conc_ct  <- (sum(null_conc_ct_global  >= obs_conc_ct_mean)  + 1) / (B + 1)
p_purity_ct <- (sum(null_purity_ct_global >= obs_purity_ct_mean) + 1) / (B + 1)
p_conc_mod <- (sum(null_conc_mod_global >= obs_conc_mod_mean) + 1) / (B + 1)
p_purity_mod <- (sum(null_purity_mod_global >= obs_purity_mod_mean) + 1) / (B + 1)

fold_conc_ct  <- obs_conc_ct_mean  / (mean(null_conc_ct_global)  + 1e-9)
fold_purity_ct <- obs_purity_ct_mean / (mean(null_purity_ct_global) + 1e-9)
fold_conc_mod <- obs_conc_mod_mean / (mean(null_conc_mod_global) + 1e-9)
fold_purity_mod <- obs_purity_mod_mean / (mean(null_purity_mod_global) + 1e-9)

cat("\n=== 全局随机基因集置换检验结果 ===\n")
cat(sprintf("细胞亚群层 conc:  观测 %.3f vs 随机 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_conc_ct_mean, mean(null_conc_ct_global), sd(null_conc_ct_global), fold_conc_ct, p_conc_ct))
cat(sprintf("细胞亚群层 purity:观测 %.3f vs 随机 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_purity_ct_mean, mean(null_purity_ct_global), sd(null_purity_ct_global), fold_purity_ct, p_purity_ct))
cat(sprintf("模块层 conc:      观测 %.3f vs 随机 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_conc_mod_mean, mean(null_conc_mod_global), sd(null_conc_mod_global), fold_conc_mod, p_conc_mod))
cat(sprintf("模块层 purity:    观测 %.3f vs 随机 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_purity_mod_mean, mean(null_purity_mod_global), sd(null_purity_mod_global), fold_purity_mod, p_purity_mod))

# ---- 逐成分结果 ----
per_comp_rows <- list()
for (j in seq_len(K)) {
  c <- components[j]
  nc <- null_conc_ct[, j]; npc <- null_purity_ct[, j]
  nm <- null_conc_mod[, j]; npm <- null_purity_mod[, j]
  per_comp_rows[[length(per_comp_rows) + 1]] <- data.frame(
    component = c, n_genes = length(comp_genes[[c]]),
    ct_conc_obs = obs_conc_ct[j], ct_conc_rand = mean(nc), ct_conc_sd = sd(nc),
    ct_conc_fold = obs_conc_ct[j] / (mean(nc) + 1e-9),
    ct_conc_p = (sum(nc >= obs_conc_ct[j]) + 1) / (B + 1),
    ct_purity_obs = obs_purity_ct[j], ct_purity_rand = mean(npc), ct_purity_sd = sd(npc),
    ct_purity_fold = obs_purity_ct[j] / (mean(npc) + 1e-9),
    ct_purity_p = (sum(npc >= obs_purity_ct[j]) + 1) / (B + 1),
    mod_conc_obs = obs_conc_mod[j], mod_conc_rand = mean(nm), mod_conc_sd = sd(nm),
    mod_conc_fold = obs_conc_mod[j] / (mean(nm) + 1e-9),
    mod_conc_p = (sum(nm >= obs_conc_mod[j]) + 1) / (B + 1),
    mod_purity_obs = obs_purity_mod[j], mod_purity_rand = mean(npm), mod_purity_sd = sd(npm),
    mod_purity_fold = obs_purity_mod[j] / (mean(npm) + 1e-9),
    mod_purity_p = (sum(npm >= obs_purity_mod[j]) + 1) / (B + 1),
    stringsAsFactors = FALSE
  )
}
per_comp <- do.call(rbind, per_comp_rows)

# ---- 写出 ----
summary_df <- data.frame(
  layer = c("celltype_conc", "celltype_purity", "module_conc", "module_purity"),
  observed = c(obs_conc_ct_mean, obs_purity_ct_mean, obs_conc_mod_mean, obs_purity_mod_mean),
  random_mean = c(mean(null_conc_ct_global), mean(null_purity_ct_global),
                  mean(null_conc_mod_global), mean(null_purity_mod_global)),
  random_sd = c(sd(null_conc_ct_global), sd(null_purity_ct_global),
                sd(null_conc_mod_global), sd(null_purity_mod_global)),
  fold_enrichment = c(fold_conc_ct, fold_purity_ct, fold_conc_mod, fold_purity_mod),
  p_value = c(p_conc_ct, p_purity_ct, p_conc_mod, p_purity_mod),
  stringsAsFactors = FALSE
)
write.csv(summary_df, file.path(dir_res, "layer_consistency_random_set_summary.csv"), row.names = FALSE)
write.csv(per_comp, file.path(dir_res, "layer_consistency_random_set_per_component.csv"), row.names = FALSE)
saveRDS(list(null_conc_ct = null_conc_ct, null_purity_ct = null_purity_ct,
             null_conc_mod = null_conc_mod, null_purity_mod = null_purity_mod),
        file.path(dir_res, "layer_consistency_random_set_null.rds"))

cat("\n已写出 layer_consistency_random_set_summary.csv\n")
cat("已写出 layer_consistency_random_set_per_component.csv\n")
cat("层间一致性随机基因集置换检验完成。\n")
