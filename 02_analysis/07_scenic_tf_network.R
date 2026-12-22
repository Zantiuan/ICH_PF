# ============================================================
# Task #49: SCENIC 转录因子调控网络分析 (SCENIC 1.3.1 API)
# 策略：initializeScenic -> runSCENIC_1(GRN) -> runSCENIC_2(regulon) -> runSCENIC_3(aucell)
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(SCENIC)
library(Seurat)
library(dplyr)
library(ggplot2)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"
dir_db  <- "E:/ich_rehab_sc/databases"

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

hvgs <- VariableFeatures(obj)
cat("高变基因数:", length(hvgs), "\n")
data_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[hvgs, ]
cat("表达矩阵:", nrow(data_mat), "基因 x", ncol(data_mat), "细胞\n")

# --- 1. 初始化 SCENIC（使用已下载的小鼠数据库）---
cat("初始化 SCENIC（小鼠数据库）...\n")
# 修复 SCENIC 1.3.1 的多个兼容性 bug：
# 1. RcisTarget datalist 将 motifAnnotations_mgi 映射为 motifAnnotations，
#    但 SCENIC 的 getDbAnnotations 用 eval(as.name("motifAnnotations_mgi")) 查找。
#    解决方案：在全局环境创建同名对象，eval 会沿环境链搜索到它。
# 2. checkAnnots 硬编码 rnktype="features"，但新版 feather 数据库使用 "motifs" 列。
#    解决方案：用 assignInNamespace 修补 checkAnnots 函数。
library(RcisTarget)
data(list = "motifAnnotations_mgi", package = "RcisTarget", verbose = FALSE)
motifAnnotations_mgi <- motifAnnotations

# 修补 checkAnnots：将 rnktype 改为 motifs
checkAnnots_patched <- function(object, motifAnnot) {
  allFeaturesInAnnot <- unlist(motifAnnot[, 1])
  featuresWithAnnot <- lapply(getDatabases(object), function(dbFile) {
    rnktype = "motifs"
    nRnks <- getRanking(RcisTarget::importRankings(dbFile, columns = rnktype))
    nRnks <- dplyr::pull(nRnks, rnktype)
    length(intersect(allFeaturesInAnnot, nRnks))/length(unique(c(allFeaturesInAnnot, nRnks)))
  })
  return(featuresWithAnnot)
}
assignInNamespace("checkAnnots", checkAnnots_patched, ns = "SCENIC")

db_files <- c(
  "mm9-500bp-upstream-7species.mc9nr.genes_vs_motifs.rankings.feather",
  "mm9-tss-centered-10kb-7species.mc9nr.genes_vs_motifs.rankings.feather"
)
scenic_options <- initializeScenic(
  org = "mgi",
  dbDir = dir_db,
  dbs = db_files,
  dbIndexCol = "motifs",
  datasetTitle = "ICH_rehab_snRNAseq",
  nCores = 1
)
saveRDS(scenic_options, file.path(dir_out, "scenic_options.rds"))
cat("SCENIC 初始化完成\n")

# --- 检查 TF 覆盖率 ---
db_tfs <- getDbTfs(scenic_options)
db_tfs_in_obj <- intersect(db_tfs, rownames(obj))
db_tfs_in_hvg <- intersect(db_tfs, hvgs)
cat("数据库 TF 总数:", length(db_tfs), "\n")
cat("在对象中的 TF:", length(db_tfs_in_obj), "\n")
cat("在 HVG 中的 TF:", length(db_tfs_in_hvg), "\n")

# 使用 HVG 作为 GRN 基因集（标准 SCENIC 做法）
# 加入所有在对象中的 TF（即使不在 HVG 中），但限制总数以控制内存
# 如果 TF 数量太多（>300），则仅使用 HVG 中的 TF
if (length(db_tfs_in_obj) > 300) {
  cat("TF 数量过多，仅使用 HVG 中的 TF 以控制内存\n")
  grn_genes <- hvgs
} else {
  cat("合并 HVG + 所有 TF（去重）\n")
  grn_genes <- unique(c(hvgs, db_tfs_in_obj))
}
cat("GRN 基因集:", length(grn_genes), "基因\n")

# 重建表达矩阵
data_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[grn_genes, ]
cat("重建表达矩阵:", nrow(data_mat), "基因 x", ncol(data_mat), "细胞\n")

# --- 子采样建 GRN（每细胞类型最多 500 细胞，控制 GENIE3 计算时间）---
set.seed(42)
ct_cells <- split(colnames(obj), obj$cell_type)
sub_cells <- unlist(lapply(ct_cells, function(x) sample(x, min(500, length(x)))))
sub_mat <- as.matrix(data_mat[, sub_cells])  # 转为稠密矩阵（GENIE3 不支持稀疏矩阵）
cat("子采样细胞数:", ncol(sub_mat), "| 矩阵已转为稠密\n")
print(table(obj$cell_type[sub_cells]))

# --- 2. 运行 GENIE3 生成 TF-target link list ---
# SCENIC 1.3.1 的 runSCENIC_1_coexNetwork2modules 需要预先生成 link list
# runGenie3 调用 GENIE3::GENIE3 计算 TF→target 权重矩阵，
# 然后将结果保存到 SCENIC 内部目录（genie3ll），供 runSCENIC_1 加载。
cat("运行 GENIE3 生成 TF-target link list (runGenie3)...\n")

# 检查是否有已完成的 GENIE3 结果（断点续跑）
genie3_ll_file <- tryCatch(
  getIntName(scenic_options, "genie3ll"),
  error = function(e) NULL
)

if (!is.null(genie3_ll_file) && file.exists(genie3_ll_file)) {
  cat("发现已完成的 GENIE3 结果，直接加载:\n", genie3_ll_file, "\n")
  linkList <- readRDS(genie3_ll_file)
} else {
  # 运行 GENIE3，将基因分为 10 部分以控制内存
  # nParts=10 → 每部分 ~200 个靶基因
  # nCores=2 减少并行内存压力（4核在多part累积后内存不足）
  # resumePreviousRun=TRUE 断点续跑（parts 1,10,2,3 已完成）
  # nTrees=300 减少计算时间（默认 1000）
  cat("子采样矩阵:", nrow(sub_mat), "基因 x", ncol(sub_mat), "细胞\n")
  linkList <- runGenie3(
    exprMat = sub_mat,
    scenicOptions = scenic_options,
    nParts = 10,
    resumePreviousRun = TRUE,
    verbose = TRUE,
    nTrees = 300
  )
  cat("GENIE3 完成，link list:", nrow(linkList), "行 (TF-target pairs)\n")
}

# --- 3. 构建 GRN（共表达网络）---
grn_file <- file.path(dir_out, "scenic_after_grn.rds")
if (file.exists(grn_file)) {
  cat("发现已完成的 GRN 结果，直接加载\n")
  scenic_options <- readRDS(grn_file)
} else {
  cat("构建共表达网络 (runSCENIC_1)...\n")
  scenic_options <- runSCENIC_1_coexNetwork2modules(
    scenic_options,
    linkList = linkList,
    verbose = TRUE
  )
  saveRDS(scenic_options, grn_file)
  cat("GRN 构建完成\n")
}

# 强制设置 nCores=1，避免 Windows 上 MulticoreParam 并行问题
# 加载的 scenic_options 可能仍保留之前的 nCores=2 设置
scenic_options@settings$nCores <- 1
cat("已强制设置 nCores=1（Windows 兼容）\n")

# --- 4. 识别 regulon ---
regul_file <- file.path(dir_out, "scenic_after_regulons.rds")
if (file.exists(regul_file)) {
  cat("发现已完成的 regulon 结果，直接加载\n")
  scenic_options <- readRDS(regul_file)
} else {
  cat("识别 regulon (runSCENIC_2)...\n")
  scenic_options <- runSCENIC_2_createRegulons(
    scenic_options,
    minGenes = 20,
    dbIndexCol = "motifs"
  )
  saveRDS(scenic_options, regul_file)
  cat("Regulon 识别完成\n")
}

# --- 提取 regulon 信息（SCENIC 1.3.1 中 regulon 存储在中间文件中，不在 @regModules 槽）---
# 从 int/2.6_regulons_asGeneSet.Rds 加载 regulon 基因集
reg_gs_file <- file.path("E:/ich_rehab_sc/int", "2.6_regulons_asGeneSet.Rds")
reg_ts_file <- file.path("E:/ich_rehab_sc/int", "2.5_regulonTargetsInfo.Rds")

reg_gene_sets <- readRDS(reg_gs_file)  # list: TF -> target gene vector
reg_targets_info <- readRDS(reg_ts_file)  # data.table: TF-target pairs with motif info

# 构建 regModules 数据框
reg_tfs <- names(reg_gene_sets)
reg_sizes <- sapply(reg_gene_sets, length)
reg_mods <- data.frame(
  TF = reg_tfs,
  regulonName = reg_tfs,  # SCENIC 1.3.1 中 regulon 名称即 TF 名
  regulonSize = reg_sizes,
  stringsAsFactors = FALSE
)
cat("Regulon 数:", nrow(reg_mods), "\n")
write.csv(reg_mods, file.path(dir_out, "scenic_regulon_info.csv"), row.names = FALSE)
cat("Regulon 信息已保存\n")

# 保存 regulon 靶基因详情（含 motif 注释）
write.csv(reg_targets_info, file.path(dir_out, "scenic_regulon_targets_info.csv"), row.names = FALSE)
cat("Regulon 靶基因详情已保存:\n", nrow(reg_targets_info), "TF-target pairs\n")

# --- 5. AUCell 打分（全细胞）---
scored_file <- file.path(dir_out, "scenic_scored_full.rds")
if (file.exists(scored_file)) {
  cat("发现已完成的 AUCell 打分结果，直接加载\n")
  scenic_options <- readRDS(scored_file)
} else {
  cat("AUCell 打分（全部细胞，runSCENIC_3）...\n")
  scenic_options <- runSCENIC_3_scoreCells(
    scenic_options,
    exprMat = data_mat,
    skipHeatmap = TRUE,
    skipTsne = TRUE
  )
  saveRDS(scenic_options, scored_file)
  cat("全细胞 AUCell 打分完成\n")
}

# --- 6. 提取 regulon 活性矩阵 ---
# SCENIC 1.3.1 中 AUC 矩阵存储在中间文件 int/3.4_regulonAUC.Rds 中
auc_mat_file <- file.path("E:/ich_rehab_sc/int", "3.4_regulonAUC.Rds")
act <- NULL

if (file.exists(auc_mat_file)) {
  act <- readRDS(auc_mat_file)
  cat("从 int/3.4_regulonAUC.Rds 加载 AUC 矩阵\n")
}

# 如果文件不存在，尝试从 settings$aucell 提取
if (is.null(act)) {
  aucell_setting <- scenic_options@settings$aucell
  if (length(aucell_setting) > 0) {
    act <- tryCatch(aucell_setting[[1]], error = function(e) NULL)
    if (!is.null(act)) cat("从 settings$aucell 加载 AUC 矩阵\n")
  }
}

if (is.null(act)) {
  cat("警告：未找到 AUC 矩阵，跳过后续分析\n")
} else {
  # 确保矩阵格式
  if (is.data.frame(act)) act <- as.matrix(act)
  cat("regulon 活性矩阵:", nrow(act), "regulon x", ncol(act), "细胞\n")

  # 关联细胞类型
  act_df <- as.data.frame(act)
  # 对齐列名到 obj
  common_cols <- intersect(colnames(act_df), colnames(obj))
  act_df <- act_df[, common_cols]
  colnames(act_df) <- common_cols
  act_df$cell_type <- obj$cell_type[common_cols]
  saveRDS(act_df, file.path(dir_out, "scenic_regulon_activity.rds"))

  # --- 7. 细胞类型特异 regulon ---
  cat("\n各细胞类型 top regulon:\n")
  reg_names <- rownames(act)
  # 构建 TF -> regulonName 映射（SCENIC 1.3.1 中两者相同）
  tf_map <- setNames(reg_mods$TF, reg_mods$regulonName)
  tf_map <- tf_map[intersect(names(tf_map), reg_names)]

  for (ct in names(table(obj$cell_type))) {
    ct_cols <- colnames(act)[obj$cell_type == ct]
    if (length(ct_cols) == 0) next
    ct_act <- act[, ct_cols, drop = FALSE]
    means <- rowMeans(ct_act, na.rm = TRUE)
    top <- names(sort(means, decreasing = TRUE)[1:5])
    cat(sprintf("  %s top: %s\n", ct,
                paste(sprintf("%s(%.2f)", tf_map[top], means[top]), collapse=", ")))
  }

  # 热图：regulon 活性（按细胞类型排序）
  cat("绘制 regulon 活性热图...\n")
  library(pheatmap)
  act_mat <- as.matrix(act)
  # 按细胞类型排序细胞
  ord <- order(obj$cell_type[colnames(act)])
  act_mat <- act_mat[, ord]
  cell_labels <- obj$cell_type[colnames(act)[ord]]
  pheatmap(act_mat, show_rownames = TRUE,
           celllabels = data.frame(cell_type = cell_labels),
           main = "Regulon activity by cell type",
           filename = file.path(dir_fig, "scenic_regulon_heatmap.png"),
           width = 12, height = 16)
  cat("热图已保存\n")
}

cat("\n=== Task #49 SCENIC 完成 ===\n")
