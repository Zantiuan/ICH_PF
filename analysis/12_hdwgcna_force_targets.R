# ============================================================
# Task #59: hdWGCNA 强制纳入 23 个靶基因
# 用现有 2000 网络基因的 12 模块特征基因(PC1)，
# 将 18 个不在网络的靶基因按相关性(pseudo-kME)强制归属到模块，
# 使模块层证据从 5 个扩到 23 个。
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(hdWGCNA)
library(Seurat)
library(Matrix)
library(irlba)

dir_out <- "E:/ich_rehab_sc/results"

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8","Mapk14",
             "Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1","Hmox1","Hif1a",
             "Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

# ---- 阶段1: 计算 12 模块特征基因（PC1），用 setdatexpr ----
cat("加载 hdWGCNA 表达矩阵...\n")
setexpr <- readRDS(file.path(dir_out, "hdwgcna_setdatexpr.rds"))
cat("对象 class:", class(setexpr), "\n")
expr <- GetAssayData(setexpr, assay = "RNA", layer = "data")
cat("表达矩阵:", nrow(expr), "基因 x", ncol(expr), "细胞\n")

modules_df <- readRDS(file.path(dir_out, "hdwgcna_modules.rds"))
mod_genes <- split(modules_df$gene_name, modules_df$module)
cat("模块数:", length(mod_genes), "\n")

eigen_mat <- matrix(NA_real_, nrow = ncol(expr), ncol = length(mod_genes))
colnames(eigen_mat) <- names(mod_genes)
rownames(eigen_mat) <- colnames(expr)

cat("计算模块特征基因(PC1)...\n")
for (i in 1:length(mod_genes)) {
  mod <- names(mod_genes)[i]
  genes_mod <- intersect(mod_genes[[mod]], rownames(expr))
  if (length(genes_mod) < 2) { cat("模块", mod, "基因<2，跳过\n"); next }
  expr_mod <- expr[genes_mod, ]  # 基因 × 细胞 稀疏
  # PCA 第一主成分（对细胞），用 irlba 省内存
  sv <- irlba(t(expr_mod), nv = 1)
  eigen_mat[, i] <- as.numeric(sv$u[, 1])
  cat("模块", mod, "基因数", length(genes_mod), "PC1 完成\n")
  rm(expr_mod, sv)
}
saveRDS(eigen_mat, file.path(dir_out, "hdwgcna_module_eigengenes.rds"))
cat("已保存 hdwgcna_module_eigengenes.rds\n")
rm(expr, setexpr)
cat("已释放 expr/setexpr\n")

# ---- 阶段2: 从原始对象取 18 个靶基因表达，计算 pseudo-kME ----
cat("加载原始对象取靶基因表达...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
targets_in_net <- intersect(targets, rownames(modules_df))   # 在网络中的 5 个
targets_out_net <- setdiff(targets, rownames(modules_df))    # 不在网络的 18 个
cat("在网络中:", length(targets_in_net), " 不在网络:", length(targets_out_net), "\n")
cat("不在网络靶基因:", paste(targets_out_net, collapse=","), "\n")

expr_targets <- GetAssayData(obj, assay = "RNA", layer = "data")[targets_out_net, ]
cat("靶基因表达矩阵:", nrow(expr_targets), "x", ncol(expr_targets), "\n")

# 计算 pseudo-kME：靶基因与每个模块特征基因的相关
kme_targets <- matrix(NA_real_, nrow = nrow(expr_targets), ncol = ncol(eigen_mat))
rownames(kme_targets) <- rownames(expr_targets)
colnames(kme_targets) <- colnames(eigen_mat)
for (g in rownames(expr_targets)) {
  g_expr <- as.numeric(expr_targets[g, ])
  for (j in 1:ncol(eigen_mat)) {
    kme_targets[g, j] <- cor(g_expr, eigen_mat[, j], use = "complete.obs")
  }
}

# 归属到最高相关性模块
max_kme <- apply(kme_targets, 1, max)
target_mod <- colnames(kme_targets)[apply(kme_targets, 1, which.max)]

forced_df <- data.frame(gene = rownames(kme_targets),
                        assigned_module = target_mod,
                        pseudo_kme = max_kme,
                        stringsAsFactors = FALSE)
# 排序
forced_df <- forced_df[order(forced_df$pseudo_kme, decreasing = TRUE), ]
write.csv(forced_df, file.path(dir_out, "hdwgcna_forced_targets.csv"), row.names = FALSE)
cat("已写出 hdwgcna_forced_targets.csv\n")
cat("\n=== 18 个强制纳入靶基因的模块归属 ===\n")
print(forced_df)

# ---- 合并：5 个在网络（现有 kME）+ 18 个新归属，形成 23 靶基因完整模块映射 ----
in_net_rows <- list()
for (g in targets_in_net) {
  row <- modules_df[modules_df$gene_name == g, ]
  mod_g <- row$module[1]
  kme_col <- paste0("kME_", mod_g)
  kme_val <- if (kme_col %in% colnames(modules_df)) {
    modules_df[modules_df$gene_name == g, kme_col]
  } else NA_real_
  in_net_rows[[g]] <- data.frame(gene = g, module = mod_g, kME = kme_val,
                                 source = "in_network", stringsAsFactors = FALSE)
}
in_net_summary <- do.call(rbind, in_net_rows)

forced_summary <- data.frame(gene = forced_df$gene, module = forced_df$assigned_module,
                             kME = forced_df$pseudo_kme, source = "forced_assignment",
                             stringsAsFactors = FALSE)

full_map <- rbind(in_net_summary, forced_summary)
full_map <- full_map[order(full_map$gene), ]
write.csv(full_map, file.path(dir_out, "hdwgcna_target_module_full_map.csv"), row.names = FALSE)
cat("\n已写出 hdwgcna_target_module_full_map.csv（23 靶基因完整模块映射）\n")
cat("模块层证据覆盖:", length(unique(full_map$gene)), "靶基因 /", length(unique(full_map$module)), "模块\n")
cat("\n=== 23 靶基因模块归属总表 ===\n")
print(full_map)

cat("\nhdWGCNA 强制纳入完成。\n")
