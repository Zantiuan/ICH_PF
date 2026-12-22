# ============================================================
# Task #50: Slingshot 拟时序分析 + 紫苏靶点三重映射
# 策略：基于已注释对象，用 Slingshot 推断发育轨迹，
#       将紫苏有效成分靶点映射到轨迹上的细胞亚群与调控模块
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(slingshot)
library(dplyr)
library(ggplot2)
library(patchwork)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

# --- 1. 准备 Slingshot 输入 ---
# Slingshot 需要 embedding（UMAP）矩阵和 cluster 标签
# Seurat v6 中 DimReduc 的 embedding 存储在 cell.embeddings 槽中
if ("umap" %in% names(obj@reductions)) {
  emb <- as.matrix(Embeddings(obj, "umap"))
} else if ("harmony" %in% names(obj@reductions)) {
  cat("未找到 UMAP，使用 Harmony 降维结果作为替代...\n")
  emb <- as.matrix(Embeddings(obj, "harmony"))
} else {
  stop("UMAP/Harmony 未找到，无法运行 Slingshot")
}
rownames(emb) <- colnames(obj)
cat("嵌入矩阵:", nrow(emb), "细胞 x", ncol(emb), "维度\n")

# 提取 cluster 标签（用于定义轨迹线）
cluster_labels <- obj$seurat_clusters
cat("Cluster 标签数:", length(unique(cluster_labels)), "\n")
print(table(cluster_labels))

# --- 2. 运行 Slingshot ---
# slingshot v2.7.0: ... 参数会透传到内部 smooth.spline()，
# 因此不能传递 k、maxIter、verbose 等参数，只能使用默认值
sls_file <- file.path(dir_out, "slingshot_result.rds")
if (file.exists(sls_file)) {
  cat("发现已完成的 Slingshot 结果，直接加载...\n")
  sls <- readRDS(sls_file)
} else {
  cat("运行 Slingshot（使用默认参数）...\n")
  set.seed(42)
  sls <- slingshot(
    data = emb,
    clusterLabels = cluster_labels
  )
  saveRDS(sls, sls_file)
}
cat("Slingshot 完成\n")

# --- 3. 提取拟时序信息 ---
# slingPseudotime 返回矩阵：行=细胞，列=轨迹线
sling_pt_mat <- slingPseudotime(sls)
cat("伪时间矩阵:", nrow(sling_pt_mat), "细胞 x", ncol(sling_pt_mat), "轨迹线\n")

# 获取轨迹线定义（slingshot v2.7.0: PseudotimeOrdering 类，线信息在 metadata$lineages）
lineages <- sls@metadata$lineages
lineage_names <- colnames(sling_pt_mat)
cat("轨迹线数:", length(lineages), "\n")
for (i in seq_along(lineages)) {
  cat(sprintf("  %s: %s\n", lineage_names[i], paste(lineages[[i]], collapse = " -> ")))
}

# 合并为数据框
pt_df <- data.frame(
  cell = rownames(sling_pt_mat),
  pseudotime = as.numeric(sling_pt_mat),
  line = colnames(sling_pt_mat),
  stringsAsFactors = FALSE
)
# 去掉未分配到任何线的细胞（NA 值）
pt_df <- pt_df[!is.na(pt_df$pseudotime), ]
pt_df$cell_type <- obj$cell_type[pt_df$cell]
pt_df$timepoint <- obj$timepoint[pt_df$cell]
pt_df$cluster <- cluster_labels[pt_df$cell]

cat("有效细胞数:", nrow(pt_df), "\n")
saveRDS(pt_df, file.path(dir_out, "slingshot_pseudotime.rds"))

# --- 4. 可视化：UMAP 上的拟时序 ---
cat("绘制 UMAP + 拟时序...\n")
for (line in colnames(sling_pt_mat)) {
  cur_pt <- pt_df[pt_df$line == line, ]
  if (nrow(cur_pt) == 0) next
  p <- ggplot() +
    geom_point(data = data.frame(
      UMAP_1 = emb[cur_pt$cell, 1],
      UMAP_2 = emb[cur_pt$cell, 2],
      pt = cur_pt$pseudotime
    ),
    aes(x = UMAP_1, y = UMAP_2, color = pt), size = 0.5) +
    scale_color_viridis_c(option = "magma") +
    theme_minimal() +
    labs(title = paste("Slingshot line:", line),
         x = "UMAP1", y = "UMAP2", color = "Pseudotime") +
    theme(plot.title = element_text(hjust = 0.5, size = 12))
  ggsave(file.path(dir_fig, paste0("slingshot_line_", line, ".png")),
         plot = p, width = 7, height = 6, dpi = 150)
}
cat("轨迹线图已保存\n")

# --- 5. 细胞类型在拟时序上的分布 ---
cat("绘制细胞类型拟时序分布...\n")
# 对每条线，计算各细胞类型的拟时序范围
line_ct_summary <- pt_df %>%
  group_by(line, cell_type) %>%
  summarise(
    n_cells = n(),
    pt_min = min(pseudotime, na.rm = TRUE),
    pt_max = max(pseudotime, na.rm = TRUE),
    pt_mean = mean(pseudotime, na.rm = TRUE),
    .groups = "drop"
  )
saveRDS(line_ct_summary, file.path(dir_out, "slingshot_line_celltype.rds"))
print(line_ct_summary)

# 小提琴图：各细胞类型拟时序
for (line in colnames(sling_pt_mat)) {
  cur <- pt_df[pt_df$line == line, ]
  if (nrow(cur) == 0) next
  p <- ggplot(cur, aes(x = cell_type, y = pseudotime, fill = cell_type)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.15, alpha = 0.8) +
    scale_y_continuous(limits = c(0, NA)) +
    theme_minimal() +
    labs(title = paste("Pseudotime by cell type - Line:", line),
         x = NULL, y = "Pseudotime") +
    theme(plot.title = element_text(hjust = 0.5, size = 12))
  ggsave(file.path(dir_fig, paste0("slingshot_pt_celltype_", line, ".png")),
         plot = p, width = 8, height = 5, dpi = 150)
}
cat("细胞类型拟时序图已保存\n")

# --- 6. 紫苏靶点三重映射 ---
cat("\n=== 紫苏靶点三重映射 ===\n")

# 紫苏（Perilla frutescens）已知活性成分的靶点基因列表
# 使用小鼠基因符号（对象为小鼠 snRNA-seq 数据）
# 注：Tnf、Il6、Il1b、Nos2 在数据中不存在，已移除
perilla_targets <- list(
  "luteolin"       = c("Nfkb1", "Trp53", "Bax", "Bcl2", "Casp3", "Casp8", "Mapk1", "Mapk8", "Mapk14", "Pparg", "Ptgs2"),
  "rosmarinic_acid" = c("Nfkb1", "Bax", "Bcl2", "Casp3", "Sod1", "Sod2", "Cat", "Gpx1", "Nqo1", "Hmox1", "Ptgs2"),
  "perilla_aldehyde" = c("Nfkb1", "Hif1a", "Vegfa", "Trp53", "Bax", "Bcl2", "Casp3", "Mapk1", "Mapk14", "Akt1", "Mtor"),
  "apigenin"       = c("Nfkb1", "Trp53", "Bax", "Bcl2", "Casp3", "Mapk1", "Mapk8", "Pparg", "Ptgs2", "Cdkn1a"),
  "perilla_ketone" = c("Nfkb1", "Hif1a", "Vegfa", "Trp53", "Bax", "Casp3", "Mapk1", "Akt1", "Mtor", "Mmp9")
)

# 加载 hdWGCNA 模块信息（如果存在）
modules_df <- NULL
if (file.exists(file.path(dir_out, "hdwgcna_modules.rds"))) {
  modules_df <- readRDS(file.path(dir_out, "hdwgcna_modules.rds"))
  cat("已加载 hdWGCNA 模块信息\n")
}

# 加载 SCENIC regulon 信息（从中间文件 CSV 加载，SCENIC 1.3.1 不使用 @regModules 槽）
scenic_reg_info <- NULL
scenic_reg_targets <- NULL
if (file.exists(file.path(dir_out, "scenic_regulon_targets_info.csv"))) {
  scenic_reg_targets <- read.csv(file.path(dir_out, "scenic_regulon_targets_info.csv"), stringsAsFactors = FALSE)
  cat("已加载 SCENIC regulon 靶基因信息:\n", nrow(scenic_reg_targets), "TF-target pairs\n")
}

# 构建三重映射结果
mapping_results <- data.frame()

for (cmpd in names(perilla_targets)) {
  targets <- perilla_targets[[cmpd]]
  cat(sprintf("\n成分: %s (%d 靶点)\n", cmpd, length(targets)))

  # 确保靶点基因在对象中
  targets_in_obj <- intersect(targets, rownames(obj))
  cat(sprintf("  在对象中的靶点: %d\n", length(targets_in_obj)))

  if (length(targets_in_obj) == 0) next

  # --- 映射1: 靶点 → 细胞亚群表达 ---
  # 计算每个靶点在各细胞类型的平均表达
  expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[targets_in_obj, ]
  # 按细胞类型分组计算均值表达（基因 × 细胞类型）
  ct_names <- unique(obj$cell_type[colnames(expr_mat)])
  ct_expr_list <- lapply(ct_names, function(ct) {
    ct_cells <- intersect(colnames(obj)[obj$cell_type == ct], colnames(expr_mat))
    if (length(ct_cells) > 0) {
      rowMeans(expr_mat[, ct_cells, drop = FALSE])
    } else {
      rep(NA_real_, nrow(expr_mat))
    }
  })
  ct_expr_df <- do.call(rbind, lapply(seq_along(ct_names), function(i) {
    data.frame(
      component = cmpd,
      gene = rownames(expr_mat),
      cell_type = ct_names[i],
      mean_expr = ct_expr_list[[i]],
      stringsAsFactors = FALSE
    )
  }))

  # 找到表达最高的细胞类型
  for (gene in targets_in_obj) {
    gene_expr <- ct_expr_df[ct_expr_df$gene == gene, ]
    top_ct <- gene_expr[which.max(gene_expr$mean_expr), ]
    mapping_results <- rbind(mapping_results, data.frame(
      component = cmpd,
      target_gene = gene,
      mapping_type = "gene_to_celltype",
      mapped_entity = top_ct$cell_type,
      score = top_ct$mean_expr,
      stringsAsFactors = FALSE
    ))
  }

  # --- 映射2: 靶点 → hdWGCNA 模块 ---
  if (!is.null(modules_df)) {
    # 检查靶点是否在任何模块中
    for (gene in targets_in_obj) {
      gene_mod <- modules_df[modules_df$gene_name == gene, ]
      if (nrow(gene_mod) > 0) {
        # 获取该基因所在模块的 kME 值
        mod_name <- gene_mod$module[1]
        kme_col <- paste0("kME_", mod_name)
        kme_val <- if (kme_col %in% colnames(modules_df)) gene_mod[[kme_col]][[1]] else NA
        mapping_results <- rbind(mapping_results, data.frame(
          component = cmpd,
          target_gene = gene,
          mapping_type = "gene_to_module",
          mapped_entity = mod_name,
          score = kme_val,
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # --- 映射3: 靶点 → SCENIC regulon（通过 TF-靶基因关系） ---
  if (!is.null(scenic_reg_targets)) {
    # scenic_reg_targets 包含 TF, gene, bestMotif, NES 等列
    # 检查靶点基因是否在 regulon 靶基因列表中
    for (gene in targets_in_obj) {
      gene_regs <- scenic_reg_targets[scenic_reg_targets$gene == gene, ]
      if (nrow(gene_regs) > 0) {
        for (i in 1:nrow(gene_regs)) {
          mapping_results <- rbind(mapping_results, data.frame(
            component = cmpd,
            target_gene = gene,
            mapping_type = "gene_to_regulon",
            mapped_entity = paste0(gene_regs$TF[i], "_regulon"),
            score = if (!is.na(gene_regs$NES[i])) gene_regs$NES[i] else NA,
            stringsAsFactors = FALSE
          ))
        }
      }
    }
  }
}

# 保存三重映射结果
if (nrow(mapping_results) > 0) {
  saveRDS(mapping_results, file.path(dir_out, "perilla_triple_mapping.rds"))
  cat("\n=== 三重映射汇总 ===\n")
  print(table(mapping_results[, c("mapping_type")]))
  cat("\n各成分映射条目数:\n")
  print(table(mapping_results[, c("component")]))

  # 保存为 CSV 便于查阅
  write.csv(mapping_results,
            file.path(dir_out, "perilla_triple_mapping.csv"),
            row.names = FALSE)
  cat("三重映射结果已保存 (CSV + RDS)\n")
} else {
  cat("警告：未产生任何映射结果\n")
}

cat("\n=== Task #50 Slingshot + 三重映射 完成 ===\n")
