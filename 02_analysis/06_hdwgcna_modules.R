# ============================================================
# Task #48: hdWGCNA 基因共表达模块分析
# 输入：ich_integrated_annotated.rds
# 策略：高变基因 -> 轻量对象 -> metacell(按细胞类型) -> 建网 -> 模块
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(hdWGCNA)
library(tidyverse)
library(patchwork)
library(ggplot2)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

# --- 构建轻量对象（仅高变基因，去掉 scale.data 稠密矩阵以省内存）---
hvgs <- VariableFeatures(obj)
cat("高变基因数:", length(hvgs), "\n")
light <- obj[hvgs, ]
# 尝试去掉 scale.data 层（Seurat v6）
ok <- tryCatch({
  light[["RNA"]]@layers$scale.data <- NULL
  TRUE
}, error = function(e) { cat("去 scale.data 失败:", conditionMessage(e), "\n"); FALSE })
cat("scale.data 已移除:", ok, "\n")
rm(obj); gc()

# 保留元数据与 UMAP
light$cell_type   <- light$cell_type
light$timepoint   <- light$timepoint
light$seurat_clusters <- light$seurat_clusters
if ("umap" %in% rownames(light@reductions)) {
  light[["umap"]] <- light[["umap"]]
}
cat("轻量对象:", ncol(light), "细胞,", nrow(light), "基因\n")

# --- hdWGCNA 多线程（函数在 WGCNA 包）---
tryCatch({
  WGCNA::enableWGCNAThreads(nThreads = 4)
  cat("WGCNA 多线程已启用\n")
}, error = function(e) cat("多线程启用跳过（将单线程运行）:", conditionMessage(e), "\n"))

# --- 1. Setup ---
setup_file <- file.path(dir_out, "hdwgcna_setup.rds")
if (file.exists(setup_file)) {
  cat("加载已保存的 Setup 对象...\n")
  wgcna_obj <- readRDS(setup_file)
  cat("Setup 对象已加载\n")
} else {
  cat("SetupForWGCNA...\n")
  wgcna_obj <- SetupForWGCNA(
    light,
    wgcna_name = "ich_hdwgcna",
    features = hvgs,
    verbose = TRUE
  )
  saveRDS(wgcna_obj, setup_file)
  cat("Setup 完成，已保存\n")
}

# --- 2. Metacells（按细胞类型聚合）---
meta_file <- file.path(dir_out, "hdwgcna_metacells.rds")
if (file.exists(meta_file)) {
  cat("加载已保存的 Metacells 对象...\n")
  wgcna_obj <- readRDS(meta_file)
  cat("Metacells 对象已加载\n")
} else {
  cat("构建 Metacells（按 cell_type）...\n")
  wgcna_obj <- MetacellsByGroups(
    wgcna_obj,
    group.by = "cell_type",
    ident.group = "cell_type",
    k = 50,
    max_shared = 10,
    target_metacells = 2000,
    verbose = TRUE
  )
  saveRDS(wgcna_obj, meta_file)
}
cat("Metacells 完成，数量:", ncol(wgcna_obj), "\n")
print(table(wgcna_obj$cell_type))

# --- 3. 归一化 metacell ---
cat("NormalizeMetacells...\n")
wgcna_obj <- NormalizeMetacells(wgcna_obj)

# --- 4. 设置表达矩阵（所有细胞类型）---
cat("SetDatExpr...\n")
group_names <- names(table(wgcna_obj$cell_type))
wgcna_obj <- SetDatExpr(
  wgcna_obj,
  group_name = group_names,
  group.by = "cell_type",
  assay = "RNA",
  verbose = TRUE
)
saveRDS(wgcna_obj, file.path(dir_out, "hdwgcna_setdatexpr.rds"))
cat("SetDatExpr 完成\n")

# --- 5. 测试 soft power ---
cat("TestSoftPowers...\n")
wgcna_obj <- TestSoftPowers(wgcna_obj, networkType = "signed")
# PlotSoftPowers 可能返回 list，用 tryCatch 避免绘图失败中断分析
tryCatch({
  p_sp <- PlotSoftPowers(wgcna_obj)
  # 如果返回 list，取第一个元素
  if (is.list(p_sp) && length(p_sp) > 0) p_sp <- p_sp[[1]]
  if (inherits(p_sp, "ggplot")) {
    ggsave(file.path(dir_fig, "hdwgcna_softpowers.png"), plot = p_sp,
           width = 8, height = 6, dpi = 150)
    cat("Soft power 图已保存\n")
  } else {
    cat("Soft power 图类型不支持保存，跳过\n")
  }
}, error = function(e) cat("Soft power 图保存跳过:", conditionMessage(e), "\n"))

# 提取最优 soft power（多种尝试，兜底 6）
opt_sp <- tryCatch({
  # hdWGCNA 内部常存有推荐值
  v <- wgcna_obj@soft_power
  if (is.numeric(v)) v else 6
}, error = function(e) NULL)
if (is.null(opt_sp)) opt_sp <- 6
cat("选用 soft_power =", opt_sp, "\n")

# --- 6. 构建网络 ---
cat("ConstructNetwork...\n")
wgcna_obj <- ConstructNetwork(
  wgcna_obj,
  soft_power = opt_sp,
  networkType = "signed",
  minModuleSize = 30,
  mergeCutHeight = 0.25,
  verbose = TRUE
)
saveRDS(wgcna_obj, file.path(dir_out, "hdwgcna_network.rds"))
cat("网络构建完成\n")

# --- 7. 模块特征基因 ---
cat("ModuleEigengenes...\n")
wgcna_obj <- ModuleEigengenes(wgcna_obj, verbose = TRUE)
wgcna_obj <- ModuleConnectivity(wgcna_obj)
saveRDS(wgcna_obj, file.path(dir_out, "hdwgcna_final.rds"))
cat("hdWGCNA 最终对象已保存\n")

# --- 8. 模块概览 ---
modules <- GetModules(wgcna_obj)
cat("\n模块概览:\n")
print(table(modules$module))
cat("模块数:", length(unique(modules$module)), "\n")

# 保存模块分配表
saveRDS(modules, file.path(dir_out, "hdwgcna_modules.rds"))
cat("=== Task #48 hdWGCNA 完成 ===\n")
print(wgcna_obj)
