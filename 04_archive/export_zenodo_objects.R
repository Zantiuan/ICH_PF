# ============================================================
# 导出 Zenodo 瘦身归档对象（V21 投稿前终审 A 级：让 Data availability 声明经得起核对）
#
# 导出内容（写入 upload_package/zenodo/objects/）：
#   1. cell_metadata.rds            —— 整合对象全部细胞元数据（144,724 核 × 全部列）
#   2. umap_embedding.rds           —— UMAP 嵌入（144,724 × 2）
#   3. pseudobulk_counts_per_sample.rds —— 全基因 counts pseudobulk 矩阵（基因 × 72 样本）
#   4. pseudobulk_targets_per_sample_celltype.rds —— 23 靶基因 ×（样本×细胞类型）lognorm 均值
#   5. hdwgcna_modules_kme.csv      —— 模块指派 + kME 表（2000 基因 × 15 列）
#   6. scenic_aucell_activity.rds   —— AUCell 活性矩阵（144,724 细胞 × 56 regulon）
#   7. scenic_regulon_info.csv      —— regulon 列表（自 results 复制）
#   8. scenic_regulon_targets_info.csv —— regulon 靶基因表（自 results 复制）
#   9. slingshot_lineage_assignments.csv —— 445,699 条核–谱系指派表
#
# 原始 count 矩阵不导出（CNGB CNP0006428 已有，声明中写明）。
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(Matrix)

dir_res  <- "E:/ich_rehab_sc/results"
out_dir  <- "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/upload_package/zenodo/objects"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

# ---------- 1-4：整合对象（一次读取，提取元数据 / UMAP / pseudobulk） ----------
cat("[1/4] 读取整合对象 ich_integrated_annotated.rds ...\n")
obj <- readRDS(file.path(dir_res, "ich_integrated_annotated.rds"))
cat("    对象:", class(obj), " 细胞数:", ncol(obj), " 基因数:", nrow(obj), "\n")
cat("    元数据列:", paste(colnames(obj@meta.data), collapse=", "), "\n")
cat("    reductions:", paste(names(obj@reductions), collapse=", "), "\n")

# 1. 细胞元数据
meta <- as.data.frame(obj@meta.data)
saveRDS(meta, file.path(out_dir, "cell_metadata.rds"))
cat("[1] cell_metadata.rds:", nrow(meta), "x", ncol(meta), "\n")

# 2. UMAP 嵌入
umap_name <- if ("umap" %in% names(obj@reductions)) "umap" else names(obj@reductions)[1]
umap <- obj[[umap_name]]
saveRDS(umap, file.path(out_dir, "umap_embedding.rds"))
cat("[2] umap_embedding.rds:", nrow(umap), "x", ncol(umap), " (reduction:", umap_name, ")\n")

# 3. 全基因 counts pseudobulk（基因 × 72 样本）
cids     <- colnames(obj)
sample_s <- sub("_CELL.*$", "", cids)
sample_levels <- unique(sample_s)
cat("[3] 构建 counts pseudobulk ...\n")
# 基因名以对象 feature names 为准（layers 内矩阵行名可能为空，按位置对应）
genes <- rownames(obj)
cnt <- obj[["RNA"]]@layers$counts
G <- sparseMatrix(i = seq_along(sample_s), j = match(sample_s, sample_levels),
                  x = 1, dims = c(length(sample_s), length(sample_levels)))
PB_counts <- as(cnt %*% G, "dgeMatrix")
dimnames(PB_counts) <- list(genes, sample_levels)
saveRDS(PB_counts, file.path(out_dir, "pseudobulk_counts_per_sample.rds"))
cat("    pseudobulk_counts_per_sample.rds:", nrow(PB_counts), "基因 x", ncol(PB_counts), "样本\n")
rm(cnt, G, PB_counts); gc()

# 4. 23 靶基因 ×（样本×细胞类型）lognorm 均值
cat("[4] 构建靶基因 pseudobulk（样本 × 细胞类型）...\n")
ln <- obj[["RNA"]]@layers$data
# layers 行名为空：用对象 feature names 定位靶基因的行位置
tpos <- match(targets, genes)
if (any(is.na(tpos))) {
  stop("以下靶基因不在对象中: ", paste(targets[is.na(tpos)], collapse=", "))
}
cell_type <- obj$cell_type
grp <- paste(sample_s, cell_type, sep = "\t")
grp_levels <- unique(grp)
G2 <- sparseMatrix(i = seq_along(grp), j = match(grp, grp_levels),
                   x = 1, dims = c(length(grp), length(grp_levels)))
grp_size <- colSums(G2)
tmat <- ln[tpos, , drop = FALSE]
PB_t <- as(tmat %*% G2, "dgeMatrix") / rep(grp_size, each = nrow(tmat))
dimnames(PB_t) <- list(targets, grp_levels)
saveRDS(PB_t, file.path(out_dir, "pseudobulk_targets_per_sample_celltype.rds"))
cat("    pseudobulk_targets_per_sample_celltype.rds:", nrow(PB_t), "靶基因 x", ncol(PB_t), "组\n")
rm(ln, G2, PB_t, tmat, grp, grp_levels, grp_size, tpos, genes); gc()
rm(obj); gc()
cat("整合对象已释放。\n")

# ---------- 5：hdWGCNA 模块指派 + kME ----------
cat("[5] 导出 hdWGCNA 模块与 kME ...\n")
mods <- readRDS(file.path(dir_res, "hdwgcna_modules.rds"))
write.csv(mods, file.path(out_dir, "hdwgcna_modules_kme.csv"), row.names = FALSE)
cat("    hdwgcna_modules_kme.csv:", nrow(mods), "x", ncol(mods), "\n")

# ---------- 6：SCENIC AUCell 活性矩阵 ----------
cat("[6] 导出 SCENIC AUCell 矩阵 ...\n")
aucell <- readRDS(file.path(dir_res, "scenic_regulon_activity.rds"))
saveRDS(aucell, file.path(out_dir, "scenic_aucell_activity.rds"))
cat("    scenic_aucell_activity.rds:", nrow(aucell), "x", ncol(aucell), "\n")

# ---------- 7-8：regulon 列表（复制自 results） ----------
cat("[7] 复制 regulon 列表 ...\n")
file.copy(file.path(dir_res, "scenic_regulon_info.csv"),
          file.path(out_dir, "scenic_regulon_info.csv"), overwrite = TRUE)
file.copy(file.path(dir_res, "scenic_regulon_targets_info.csv"),
          file.path(out_dir, "scenic_regulon_targets_info.csv"), overwrite = TRUE)
cat("    已复制 scenic_regulon_info.csv / scenic_regulon_targets_info.csv\n")

# ---------- 9：Slingshot 谱系指派表 ----------
cat("[8] 导出谱系指派表 ...\n")
sling <- readRDS(file.path(dir_res, "slingshot_pseudotime.rds"))
write.csv(sling, file.path(out_dir, "slingshot_lineage_assignments.csv"), row.names = FALSE)
cat("    slingshot_lineage_assignments.csv:", nrow(sling), "x", ncol(sling), "\n")

# ---------- 汇总 ----------
cat("\n===== 导出完成，对象清单与体积 =====\n")
fs <- list.files(out_dir, full.names = TRUE)
for (f in fs) {
  cat(sprintf("  %-50s %10.2f MB\n", basename(f), file.info(f)$size / 1024^2))
}
cat("合计:", sprintf("%.2f MB", sum(file.info(fs)$size) / 1024^2), "\n")
