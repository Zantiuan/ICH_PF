# ============================================================
# Task #65: 层间一致性置换检验（回应审稿断点 1：三层映射不独立）
#
# 三层映射：
#   Layer 1: 成分 → 靶基因（固定，文献）
#   Layer 2: 靶基因 → 细胞亚群（置换检验 top 细胞类型）
#   Layer 3: 靶基因 → 模块（hdWGCNA）
#
# 审稿质疑：三层共享靶基因，convergence 可能平凡成立。
# 检验设计：
#   - 一致性度量：对每个成分，其靶基因向单一实体的集中度
#       conc  = top 实体计数 / 基因数（top 实体占比）
#       purity = sum(比例^2)（纯度，越接近 1 越集中）
#   - 置换：对每个成分，打乱其靶基因的 Layer2/Layer3 标签
#     （保持 Layer1 成分-基因归属固定），重算集中度，构建零分布
#   - 检验：观测集中度 vs 置换期望，经验 P 值 + 富集倍数
#   - 输出：全局与逐成分的观测/置换/P 值/富集倍数
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(dplyr)

dir_res <- "E:/ich_rehab_sc/results"
B <- 1000
set.seed(42)

# ---- 读取三层映射数据 ----
triple <- read.csv(file.path(dir_res, "perilla_triple_mapping.csv"),
                   stringsAsFactors = FALSE)
mod_map <- read.csv(file.path(dir_res, "hdwgcna_target_module_full_map.csv"),
                    stringsAsFactors = FALSE)

# Layer 1: 成分 → 靶基因（所有行的 component-target_gene）
layer1 <- distinct(triple[, c("component", "target_gene")])

# Layer 2: 靶基因 → 细胞亚群（gene_to_celltype，每基因一个 top 细胞类型）
layer2 <- triple[triple$mapping_type == "gene_to_celltype",
                 c("target_gene", "mapped_entity")]
layer2 <- layer2[!duplicated(layer2$target_gene), ]
layer2$celltype <- layer2$mapped_entity

# Layer 3: 靶基因 → 模块（hdWGCNA 全量映射，23 基因齐全）
layer3 <- mod_map[, c("gene", "module")]

cat("Layer1:", nrow(layer1), "成分-基因对;", n_distinct(layer1$component), "成分\n")
cat("Layer2:", nrow(layer2), "基因-细胞类型\n")
cat("Layer3:", nrow(layer3), "基因-模块\n")

# ---- 每基因的下游标签 ----
gene_ct  <- setNames(layer2$celltype, layer2$target_gene)
gene_mod <- setNames(layer3$module,  layer3$gene)

# 成分列表与每成分基因集合
components  <- sort(unique(layer1$component))
comp_genes  <- split(layer1$target_gene, layer1$component)

# 完整性检查：每成分基因均在 gene_ct / gene_mod 中
for (c in components) {
  miss_ct  <- setdiff(comp_genes[[c]], names(gene_ct))
  miss_mod <- setdiff(comp_genes[[c]], names(gene_mod))
  if (length(miss_ct) > 0) stop("成分", c, "缺细胞类型标签: ", paste(miss_ct, collapse=","))
  if (length(miss_mod) > 0) stop("成分", c, "缺模块标签: ", paste(miss_mod, collapse=","))
}
cat("标签完整性检查通过\n")

# ---- 观测集中度 ----
conc_ct  <- sapply(components, function(c) {
  g <- comp_genes[[c]]; tab <- table(gene_ct[g]); max(tab) / length(g)
})
purity_ct <- sapply(components, function(c) {
  g <- comp_genes[[c]]; p <- table(gene_ct[g]) / length(g); sum(p^2)
})
conc_mod  <- sapply(components, function(c) {
  g <- comp_genes[[c]]; tab <- table(gene_mod[g]); max(tab) / length(g)
})
purity_mod <- sapply(components, function(c) {
  g <- comp_genes[[c]]; p <- table(gene_mod[g]) / length(g); sum(p^2)
})

obs_conc_ct  <- mean(conc_ct);  obs_purity_ct <- mean(purity_ct)
obs_conc_mod <- mean(conc_mod); obs_purity_mod <- mean(purity_mod)

cat("\n=== 观测集中度（全局均值）===\n")
cat(sprintf("细胞亚群层: conc %.3f  purity %.3f\n", obs_conc_ct, obs_purity_ct))
cat(sprintf("模块层:     conc %.3f  purity %.3f\n", obs_conc_mod, obs_purity_mod))

# ---- 置换检验（逐成分打乱下游标签）----
cat("\n置换检验（B =", B, "）...\n")
K <- length(components)
null_conc_ct  <- numeric(B); null_purity_ct  <- numeric(B)
null_conc_mod <- numeric(B); null_purity_mod <- numeric(B)
null_conc_ct_comp  <- matrix(NA_real_, B, K)
null_conc_mod_comp <- matrix(NA_real_, B, K)

for (b in 1:B) {
  for (j in seq_along(components)) {
    c <- components[j]; g <- comp_genes[[c]]; n <- length(g)
    # Layer 2：打乱细胞类型标签
    perm_ct <- sample(gene_ct[g])
    tab_ct <- table(perm_ct)
    null_conc_ct_comp[b, j] <- max(tab_ct) / n
    null_conc_ct[b] <- null_conc_ct[b] + max(tab_ct) / n  # 累加，稍后除 K
    pp <- tab_ct / n; null_purity_ct_comp_tmp <- sum(pp^2)
    null_purity_ct[b] <- null_purity_ct[b] + sum(pp^2)
    # Layer 3：打乱模块标签
    perm_mod <- sample(gene_mod[g])
    tab_mod <- table(perm_mod)
    null_conc_mod_comp[b, j] <- max(tab_mod) / n
    null_conc_mod[b] <- null_conc_mod[b] + max(tab_mod) / n
    ppm <- tab_mod / n; null_purity_mod[b] <- null_purity_mod[b] + sum(ppm^2)
  }
}
null_conc_ct <- null_conc_ct / K; null_purity_ct <- null_purity_ct / K
null_conc_mod <- null_conc_mod / K; null_purity_mod <- null_purity_mod / K

# ---- 经验 P 值与富集倍数 ----
p_conc_ct  <- (sum(null_conc_ct  >= obs_conc_ct)  + 1) / (B + 1)
p_purity_ct <- (sum(null_purity_ct >= obs_purity_ct) + 1) / (B + 1)
p_conc_mod <- (sum(null_conc_mod >= obs_conc_mod) + 1) / (B + 1)
p_purity_mod <- (sum(null_purity_mod >= obs_purity_mod) + 1) / (B + 1)

fold_conc_ct  <- obs_conc_ct  / (mean(null_conc_ct)  + 1e-9)
fold_purity_ct <- obs_purity_ct / (mean(null_purity_ct) + 1e-9)
fold_conc_mod <- obs_conc_mod / (mean(null_conc_mod) + 1e-9)
fold_purity_mod <- obs_purity_mod / (mean(null_purity_mod) + 1e-9)

cat("\n=== 全局置换检验结果 ===\n")
cat(sprintf("细胞亚群层 conc:  观测 %.3f vs 置换 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_conc_ct, mean(null_conc_ct), sd(null_conc_ct), fold_conc_ct, p_conc_ct))
cat(sprintf("细胞亚群层 purity:观测 %.3f vs 置换 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_purity_ct, mean(null_purity_ct), sd(null_purity_ct), fold_purity_ct, p_purity_ct))
cat(sprintf("模块层 conc:      观测 %.3f vs 置换 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_conc_mod, mean(null_conc_mod), sd(null_conc_mod), fold_conc_mod, p_conc_mod))
cat(sprintf("模块层 purity:    观测 %.3f vs 置换 %.3f±%.3f  倍数 %.2f  P=%.4f\n",
            obs_purity_mod, mean(null_purity_mod), sd(null_purity_mod), fold_purity_mod, p_purity_mod))

# ---- 逐成分结果 ----
per_comp_rows <- list()
for (j in seq_along(components)) {
  c <- components[j]; g <- comp_genes[[c]]; n <- length(g)
  tab_ct <- table(gene_ct[g]); tab_mod <- table(gene_mod[g])
  per_comp_rows[[length(per_comp_rows) + 1]] <- data.frame(
    component = c, n_genes = n,
    ct_conc_obs = max(tab_ct)/n, ct_purity_obs = sum((tab_ct/n)^2),
    ct_conc_perm = mean(null_conc_ct_comp[, j]), ct_conc_p = (sum(null_conc_ct_comp[, j] >= max(tab_ct)/n)+1)/(B+1),
    mod_conc_obs = max(tab_mod)/n, mod_purity_obs = sum((tab_mod/n)^2),
    mod_conc_perm = mean(null_conc_mod_comp[, j]), mod_conc_p = (sum(null_conc_mod_comp[, j] >= max(tab_mod)/n)+1)/(B+1),
    stringsAsFactors = FALSE
  )
}
per_comp <- do.call(rbind, per_comp_rows)

# ---- 写出 ----
summary_df <- data.frame(
  layer = c("celltype_conc", "celltype_purity", "module_conc", "module_purity"),
  observed = c(obs_conc_ct, obs_purity_ct, obs_conc_mod, obs_purity_mod),
  perm_mean = c(mean(null_conc_ct), mean(null_purity_ct), mean(null_conc_mod), mean(null_purity_mod)),
  perm_sd = c(sd(null_conc_ct), sd(null_purity_ct), sd(null_conc_mod), sd(null_purity_mod)),
  fold_enrichment = c(fold_conc_ct, fold_purity_ct, fold_conc_mod, fold_purity_mod),
  p_value = c(p_conc_ct, p_purity_ct, p_conc_mod, p_purity_mod),
  stringsAsFactors = FALSE
)
write.csv(summary_df, file.path(dir_res, "layer_consistency_permutation_summary.csv"), row.names = FALSE)
write.csv(per_comp, file.path(dir_res, "layer_consistency_per_component.csv"), row.names = FALSE)
saveRDS(list(null_conc_ct = null_conc_ct, null_purity_ct = null_purity_ct,
             null_conc_mod = null_conc_mod, null_purity_mod = null_purity_mod,
             null_conc_ct_comp = null_conc_ct_comp, null_conc_mod_comp = null_conc_mod_comp),
        file.path(dir_res, "layer_consistency_null_distribution.rds"))

cat("\n已写出 layer_consistency_permutation_summary.csv\n")
cat("已写出 layer_consistency_per_component.csv\n")
cat("层间一致性置换检验完成。\n")
