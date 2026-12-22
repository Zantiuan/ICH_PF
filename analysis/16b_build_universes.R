# ============================================================
# Task #65 (步骤A): 构建层间一致性检验的"全转录组标签宇宙"
#
# 背景：原 16_layer_consistency_perm.R 退化（sd=0, P=1），因其在
#       同一组基因内部打乱标签，而 conc/purity 只依赖标签多重集，
#       与哪个基因带哪个标签无关 —— 数学上必然恒定。
#
# 修正设计：随机基因集置换检验。为全转录组每个基因分配：
#   - 细胞类型标签：对 9 细胞类型平均表达取 argmax（与观测映射同口径，
#     即 ich_integrated_annotated.rds 的 log-normalized data 层）
#   - 模块标签：与 12 个 hdWGCNA 模块特征基因(PC1)的相关取 argmax
#     （与 12_hdwgcna_force_targets.R 的 pseudo-kME 口径一致）
# 以此宇宙为随机抽样池，对每个成分的靶基因集抽取等量随机基因，
# 构建集中度的零分布，检验观测集中度是否显著高于随机期望。
#
# 输出：
#   results/layer_universe_celltype.rds   (gene -> 细胞类型标签)
#   results/layer_universe_module.rds     (gene -> 模块标签)
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
suppressMessages({
  library(Seurat)
  library(Matrix)
})

dir_out <- "E:/ich_rehab_sc/results"

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

cat("加载注释后对象 ich_integrated_annotated.rds ...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

# log-normalized 表达矩阵 (基因 × 细胞) —— 与观测映射同口径
data_mat <- GetAssayData(obj, assay = "RNA", layer = "data")
cat("表达矩阵:", nrow(data_mat), "基因 x", ncol(data_mat), "细胞\n")

cell_type <- obj$cell_type[colnames(data_mat)]
cat("细胞类型:", paste(sort(unique(cell_type)), collapse = ", "), "\n")

# ============================================================
# 宇宙 1: 细胞类型标签（每基因 = 平均表达最高的细胞类型）
# ============================================================
cat("\n构建细胞类型标签宇宙...\n")
ct_names <- sort(unique(cell_type))
# 逐细胞类型计算每基因平均表达，拼成 genes × celltypes 矩阵
mean_mat <- sapply(ct_names, function(ct) {
  idx <- which(cell_type == ct)
  rowMeans(data_mat[, idx, drop = FALSE])
})
colnames(mean_mat) <- ct_names
rownames(mean_mat) <- rownames(data_mat)
cat("平均表达矩阵:", nrow(mean_mat), "基因 x", ncol(mean_mat), "细胞类型\n")

gene_ct <- ct_names[apply(mean_mat, 1, which.max)]
names(gene_ct) <- rownames(mean_mat)
gene_ct <- gene_ct[!is.na(gene_ct)]
cat("细胞类型标签宇宙:", length(gene_ct), "基因\n")
print(table(gene_ct))

# ---- 一致性校验：23 靶基因的标签应与观测映射一致 ----
cat("\n=== 细胞类型宇宙 vs 观测映射 一致性校验 ===\n")
triple <- read.csv(file.path(dir_out, "perilla_triple_mapping.csv"),
                   stringsAsFactors = FALSE)
obs_ct <- triple[triple$mapping_type == "gene_to_celltype", ]
obs_ct <- obs_ct[!duplicated(obs_ct$target_gene), ]
obs_ct_map <- setNames(obs_ct$mapped_entity, obs_ct$target_gene)

match_ct <- 0; tot_ct <- 0
for (g in targets) {
  if (g %in% names(obs_ct_map) && g %in% names(gene_ct)) {
    tot_ct <- tot_ct + 1
    if (obs_ct_map[[g]] == gene_ct[[g]]) match_ct <- match_ct + 1
    else cat(sprintf("  [不一致] %s: 观测=%s 宇宙=%s\n", g, obs_ct_map[[g]], gene_ct[[g]]))
  }
}
cat(sprintf("细胞类型标签一致: %d / %d\n", match_ct, tot_ct))

# ============================================================
# 宇宙 2: 模块标签（每基因 = 与模块特征基因相关最高的模块）
# ============================================================
cat("\n构建模块标签宇宙...\n")
eigen <- readRDS(file.path(dir_out, "hdwgcna_module_eigengenes.rds"))
cat("特征基因矩阵:", nrow(eigen), "细胞 x", ncol(eigen), "模块\n")
# 对齐到表达矩阵列顺序
eigen <- eigen[colnames(data_mat), , drop = FALSE]
mod_names <- colnames(eigen)

# sum_xy[g,m] = sum_c data_mat[g,c] * eigen[c,m]
sum_xy <- data_mat %*% eigen   # 稀疏 %*% 稠密 -> genes × modules
cat("sum_xy 矩阵:", nrow(sum_xy), "基因 x", ncol(sum_xy), "模块\n")

n <- ncol(data_mat)
sum_x  <- rowSums(data_mat)          # 每基因表达和
sum_x2 <- rowSums(data_mat^2)        # 每基因表达平方和（稀疏平方不增非零）
sum_y  <- colSums(eigen)             # 每模块特征基因和
sum_y2 <- colSums(eigen^2)           # 每模块特征基因平方和

# cor[g,m] = (sum_xy - sum_x*sum_y/n) / sqrt((sum_x2 - sum_x^2/n)*(sum_y2 - sum_y^2/n))
num   <- sum_xy - outer(sum_x, sum_y) / n
den_x <- sqrt(pmax(sum_x2 - sum_x^2 / n, 0))
den_y <- sqrt(pmax(sum_y2 - sum_y^2 / n, 0))
cor_mat <- num / outer(den_x, den_y)
colnames(cor_mat) <- mod_names
rownames(cor_mat) <- rownames(data_mat)

gene_mod <- mod_names[apply(cor_mat, 1, which.max)]
names(gene_mod) <- rownames(cor_mat)
# 相关全为 NA/0 的基因给 "grey" 兜底
bad <- !(gene_mod %in% mod_names)
if (any(bad)) { gene_mod[bad] <- "grey"; cat("兜底 grey 基因数:", sum(bad), "\n") }
cat("模块标签宇宙:", length(gene_mod), "基因\n")
print(table(gene_mod))

# ---- 一致性校验：23 靶基因模块标签 vs 观测映射 ----
cat("\n=== 模块宇宙 vs 观测映射 一致性校验 ===\n")
obs_mod <- read.csv(file.path(dir_out, "hdwgcna_target_module_full_map.csv"),
                    stringsAsFactors = FALSE)
obs_mod_map <- setNames(obs_mod$module, obs_mod$gene)
match_mod <- 0; tot_mod <- 0
for (g in targets) {
  if (g %in% names(obs_mod_map) && g %in% names(gene_mod)) {
    tot_mod <- tot_mod + 1
    if (obs_mod_map[[g]] == gene_mod[[g]]) match_mod <- match_mod + 1
    else cat(sprintf("  [不一致] %s: 观测=%s 宇宙=%s\n", g, obs_mod_map[[g]], gene_mod[[g]]))
  }
}
cat(sprintf("模块标签一致: %d / %d\n", match_mod, tot_mod))

# ============================================================
# 保存宇宙
# ============================================================
saveRDS(gene_ct,  file.path(dir_out, "layer_universe_celltype.rds"))
saveRDS(gene_mod, file.path(dir_out, "layer_universe_module.rds"))
cat("\n已保存 layer_universe_celltype.rds / layer_universe_module.rds\n")

rm(obj, data_mat, mean_mat, eigen, sum_xy, cor_mat); gc()
cat("Task #65 步骤A 完成。\n")
