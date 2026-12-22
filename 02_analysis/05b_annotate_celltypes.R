# ============================================================
# 细胞类型注释（从聚类安全点继续，避免重跑 Harmony/UMAP/聚类）
# 输入：ich_integrated_clustered.rds (已含 Harmony/UMAP/聚类)
# ============================================================
library(Seurat)
library(ggplot2)
library(patchwork)
library(dplyr)

dir_out  <- "E:/ich_rehab_sc/results"
dir_fig  <- "E:/ich_rehab_sc/figures"

cat("加载聚类后对象（安全点）...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_clustered.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")
cat("各时间点细胞数:\n")
print(table(obj$timepoint))

# --- 细胞类型注释 ---
cat("细胞类型注释...\n")
marker_genes <- list(
  Neurons = c("Tubb3", "Tubb2b", "Map2", "Syt1", "Syn1", "Gabr1", "Gabr2"),
  Excitatory_Neurons = c("Slc17a7", "Rorb", "Cux1", "Satb2", "Bcl11b"),
  Inhibitory_Neurons = c("Gad1", "Gad2", "Slc32a1", "Sst", "Pvalb", "Vgat"),
  Astrocytes = c("Gfap", "Aqp4", "Aldh1l1", "Slc1a2", "Slc1a3", "S100b"),
  Oligodendrocytes = c("Mog", "Mobp", "Mbp", "Plp1", "Cnp", "Omg"),
  OPC = c("Pdgfra", "Sox10", "Cspg4", "Cspg5", "Nkx2.2"),
  Microglia = c("Aif1", "C1qa", "C1qb", "C1qc", "Cx3cr1", "P2ry12", "Csf1r", "Tmem119"),
  Endothelial = c("Clec5a", "Pecam1", "Vwf", "Flt1", "Kdr", "Adgrl2"),
  SmoothMuscle_Pericyte = c("Acta2", "Tagln", "Myh11", "Rgs5", "Des", "Actc1")
)

cat("计算细胞类型得分...\n")
data_mat <- GetAssayData(obj, assay = "RNA", layer = "data")

score_cols <- names(marker_genes)
scores <- matrix(0, nrow = length(score_cols), ncol = ncol(obj))
rownames(scores) <- score_cols
colnames(scores) <- colnames(obj)

for (i in seq_along(score_cols)) {
  ct <- score_cols[i]
  genes <- intersect(marker_genes[[ct]], rownames(obj))
  if (length(genes) >= 1) {
    cat("  计算", ct, "得分（", length(genes), "个基因）\n")
    gene_expr <- data_mat[genes, , drop = FALSE]
    scores[i, ] <- Matrix::colMeans(gene_expr)
  } else {
    cat("  跳过", ct, "（无可用标记基因）\n")
  }
}

# 基于得分分配细胞类型
cat("分配细胞类型...\n")
score_cols_valid <- score_cols[rowSums(scores) > 0]
scores_valid <- scores[score_cols_valid, ]

# max.col 按行求最大；转置后按列(每个细胞)找最高分细胞类型
idx <- max.col(t(scores_valid), ties.method = "first")
cell_types <- score_cols_valid[idx]
names(cell_types) <- colnames(scores_valid)
obj[["cell_type"]] <- cell_types
rm(scores, scores_valid, data_mat, idx, cell_types)
gc()

cat("cell_type 列已创建，长度:", length(obj$cell_type), "\n")
cat("细胞类型分布:\n")
print(table(obj$cell_type))

# --- UMAP按细胞类型 ---
p_ct <- DimPlot(obj, reduction = "umap", group.by = "cell_type", pt.size = 0.5) +
  ggtitle("UMAP by cell type")
ggsave(file.path(dir_fig, "umap_celltype.png"), plot = p_ct,
       width = 8, height = 7, dpi = 150)
cat("细胞类型UMAP图已保存\n")

# --- 各细胞类型标记基因小提琴图 ---
cat("绘制细胞类型标记基因图...\n")
rep_markers <- list(
  Neurons = "Map2",
  Excitatory_Neurons = "Slc17a7",
  Inhibitory_Neurons = "Gad1",
  Astrocytes = "Gfap",
  Oligodendrocytes = "Mbp",
  OPC = "Pdgfra",
  Microglia = "C1qa",
  Endothelial = "Pecam1",
  SmoothMuscle_Pericyte = "Acta2"
)

rep_genes <- unique(unlist(rep_markers[names(rep_markers) %in% obj$cell_type]))
if (length(rep_genes) > 0) {
  p_violin <- VlnPlot(obj, features = rep_genes, group.by = "cell_type",
                      cols = c("#E69F00", "#56B4E9", "#009E73", "#F0E442",
                               "#0072B2", "#D55E00", "#CC79A7", "#000000", "#808080"),
                      pt.size = 0.3)
  ggsave(file.path(dir_fig, "celltype_markers.png"), plot = p_violin,
         width = 12, height = 8, dpi = 150)
  cat("标记基因小提琴图已保存\n")
}

# --- 各时间点细胞类型比例 ---
cat("各时间点细胞类型比例...\n")
ct_timepoint <- as.data.frame(table(obj$timepoint, obj$cell_type))
tp_cols <- intersect(c("D1","D14","D28","D3","D7","Navie"), colnames(ct_timepoint))
ct_timepoint$prop <- ct_timepoint$Freq / rowSums(ct_timepoint[, tp_cols])
print(ct_timepoint)
saveRDS(ct_timepoint, file.path(dir_out, "celltype_timepoint.rds"))

# --- 保存对象 ---
saveRDS(obj, file.path(dir_out, "ich_integrated_annotated.rds"))
cat("对象已保存:", file.path(dir_out, "ich_integrated_annotated.rds"), "\n")
cat("=== 第二步（整合+聚类+注释）完成 ===\n")
print(obj)
