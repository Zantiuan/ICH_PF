# ============================================================
# Task #58: 补全 Slingshot 证据
# 1) 轨迹骨架图（UMAP + 10 条 lineage 骨架线）
# 2) 时间点回投图（UMAP 按 timepoint 着色）
# 3) 关键靶基因 pseudotime 表达图（主干 lineage）
# 4) 分配统计（修正 445,699 表述）
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(slingshot)
library(dplyr)
library(ggplot2)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载对象与 Slingshot 结果...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
sls <- readRDS(file.path(dir_out, "slingshot_result.rds"))

emb <- as.matrix(Embeddings(obj, "umap"))
rownames(emb) <- colnames(obj)
cat("UMAP 嵌入:", nrow(emb), "细胞 x", ncol(emb), "维\n")

lin <- sls@metadata$lineages
pt <- slingPseudotime(sls)
cluster_labels <- obj$seurat_clusters
tp_vec <- obj$timepoint

# ---- 分配统计（修正 445,699 表述）----
per_line <- colSums(!is.na(pt))
stats_df <- data.frame(
  lineage = 1:ncol(pt),
  clusters = sapply(lin, paste, collapse = "->"),
  n_cells = per_line,
  stringsAsFactors = FALSE
)
stats_df$cluster_seq <- sapply(lin, function(x) paste(x, collapse = "-"))
write.csv(stats_df[, c("lineage","cluster_seq","n_cells")],
          file.path(dir_out, "slingshot_lineage_stats.csv"), row.names = FALSE)
cat("已写出 slingshot_lineage_stats.csv\n")
cat(sprintf("总分配(多线重复计数): %d | 唯一核: %d | 平均线/核: %.2f\n",
            sum(!is.na(pt)), nrow(pt), sum(!is.na(pt))/nrow(pt)))

# ---- 图1: 轨迹骨架图 ----
# 对每条 lineage，取 cluster 序列中每个 cluster 的 UMAP 中位数，连线
skeleton_pts <- list()
for (i in 1:length(lin)) {
  seq_cl <- lin[[i]]
  pts <- sapply(seq_cl, function(cl) {
    cl_cells <- colnames(obj)[cluster_labels == as.character(cl)]
    cl_cells <- intersect(cl_cells, rownames(emb))
    if (length(cl_cells) == 0) return(c(NA, NA))
    c(median(emb[cl_cells, 1]), median(emb[cl_cells, 2]))
  })
  skeleton_pts[[i]] <- pts
}
skeleton_df <- do.call(rbind, lapply(1:length(skeleton_pts), function(i) {
  data.frame(lineage = i, UMAP1 = skeleton_pts[[i]][1, ], UMAP2 = skeleton_pts[[i]][2, ])
}))

cl_df <- data.frame(UMAP1 = emb[,1], UMAP2 = emb[,2], cluster = cluster_labels)
p_skel <- ggplot(cl_df, aes(UMAP1, UMAP2)) +
  geom_point(aes(color = cluster), size = 0.3, alpha = 0.4) +
  geom_path(data = skeleton_df, aes(UMAP1, UMAP2),
            linewidth = 1.1, color = "black", alpha = 0.85) +
  scale_color_discrete(name = "Cluster") +
  labs(title = "Slingshot trajectory skeleton (10 lineages, black lines)", x = "UMAP1", y = "UMAP2") +
  theme(plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(dir_fig, "slingshot_skeleton.png"), p_skel, width = 8, height = 7, dpi = 300)
cat("已写出 slingshot_skeleton.png\n")

# ---- 图2: 时间点回投图 ----
tp_df <- data.frame(UMAP1 = emb[,1], UMAP2 = emb[,2], timepoint = tp_vec)
tp_order <- c("Navie","D1","D3","D7","D14","D28")
# Upstream metadata stores the naive baseline as "Navie"; keep the data key unchanged
# and only relabel the displayed legend to the standard spelling "Naive".
tp_display <- c(Navie = "Naive", D1 = "D1", D3 = "D3", D7 = "D7", D14 = "D14", D28 = "D28")
p_tp <- ggplot(tp_df, aes(UMAP1, UMAP2, color = timepoint)) +
  geom_point(size = 0.4, alpha = 0.5) +
  scale_color_manual(values = setNames(c("#999999","#E64B35","#4DBBD5","#00A087","#3C5488","#B392D0"), tp_order),
                     labels = tp_display,
                     name = "Timepoint") +
  labs(title = "Timepoint projection onto UMAP", x = "UMAP1", y = "UMAP2") +
  theme(plot.title = element_text(face = "bold", size = 11))
ggsave(file.path(dir_fig, "slingshot_timepoint_umap.png"), p_tp, width = 8, height = 7, dpi = 300)
cat("已写出 slingshot_timepoint_umap.png\n")

# ---- 图3: 关键靶基因 pseudotime 表达（主干 lineage 1）----
# 主干 lineage 1: 5-17-1-11-10-12-9-6
key_genes <- c("Hmox1","Nfkb1","Ptgs2","Mapk1")
genes_in_obj <- intersect(key_genes, rownames(obj))
expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[genes_in_obj, ]
cell_ids <- colnames(obj)
pt1_vec <- as.numeric(pt[cell_ids, 1])  # 主干线1伪时间（按细胞）

pdf(file.path(dir_fig, "slingshot_gene_pseudotime.pdf"), width = 10, height = 8)
for (g in genes_in_obj) {
  g_expr <- as.numeric(expr_mat[g, ])
  df_g <- data.frame(pt = pt1_vec, expr = g_expr)
  df_g <- df_g[!is.na(df_g$pt) & !is.na(df_g$expr), ]
  p <- ggplot(df_g, aes(pt, expr)) +
    geom_point(alpha = 0.25, size = 0.6) +
    geom_smooth(method = "loess", se = FALSE, linewidth = 1) +
    labs(title = paste("Pseudotime expression:", g, "(lineage 1)"), x = "Pseudotime", y = "Expression (log-norm)") +
    theme(plot.title = element_text(face = "bold", size = 11))
  print(p)
  rm(df_g, g_expr)
}
dev.off()
cat("已写出 slingshot_gene_pseudotime.pdf\n")

cat("\nSlingshot 证据补全完成。\n")
