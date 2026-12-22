# ============================================================================
# Task #52: 53 个靶点在细胞类型和模块上的分布图
# 输入:
#   results/perilla_triple_mapping.csv   (93 条三重映射)
#   results/ich_integrated_annotated.rds (144,724 细胞注释对象)
#   results/hdwgcna_modules.rds          (12 模块基因表)
# 输出:
#   figures/target_celltype_heatmap.pdf/png
#   figures/target_celltype_dotplot.pdf/png
#   figures/target_module_kme_heatmap.pdf/png
#   figures/target_module_barplot.pdf/png
#   figures/target_distribution_overview.pdf/png
# ============================================================================
.libPaths(c("E:/R_libs", .libPaths()))
suppressPackageStartupMessages({
  library(Seurat)
  library(SummarizedExperiment)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
})

dir_res <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

# ---- 成分配色与顺序 ----
comp_order <- c("luteolin", "rosmarinic_acid", "perilla_aldehyde",
                "apigenin", "perilla_ketone")
comp_colors <- c(
  luteolin         = "#E64B35",
  rosmarinic_acid  = "#4DBBD5",
  perilla_aldehyde = "#00A087",
  apigenin         = "#8C6D31",
  perilla_ketone   = "#CC79A7"
)

mapping <- read.csv(file.path(dir_res, "perilla_triple_mapping.csv"),
                    stringsAsFactors = FALSE)

# ---- 提取 gene_to_celltype 映射 (53 条) ----
ct_map <- mapping[mapping$mapping_type == "gene_to_celltype", ]
ct_map$component <- factor(ct_map$component, levels = comp_order)
ct_map <- ct_map[order(ct_map$component, -ct_map$score), ]
cat("gene_to_celltype 映射条目:", nrow(ct_map), "\n")
cat("唯一靶点数:", length(unique(ct_map$target_gene)), "\n\n")

# ============================================================================
# 图 1: 53 个成分-靶点条目 × 10 细胞类型 平均表达热图
# 数据源: results/target_mean_expr.rds (144,724 细胞水平预计算结果)
# ============================================================================
tme <- readRDS(file.path(dir_res, "target_mean_expr.rds"))
cell_types <- tme$cell_type
cat("细胞类型:", paste(cell_types, collapse = ", "), "\n")

unique_targets <- unique(ct_map$target_gene)
ct_expr <- as.matrix(tme$mean_expr)
rownames(ct_expr) <- tme$gene
cat("表达矩阵:", nrow(ct_expr), "基因 x", ncol(ct_expr), "细胞类型\n")

# 构建 53 行 × 10 列矩阵
row_labels <- sprintf("%s  [%s]", ct_map$target_gene,
                      c("luteolin", "rosmarinic acid", "perilla aldehyde",
                        "apigenin", "perilla ketone")[as.numeric(ct_map$component)])
heat_mat <- ct_expr[ct_map$target_gene, cell_types, drop = FALSE]
rownames(heat_mat) <- row_labels

col_annot <- HeatmapAnnotation(
  "Cell type" = cell_types,
  col = list("Cell type" = setNames(hcl.colors(ncol(heat_mat), "YlOrRd"), cell_types))
)

ht <- Heatmap(
  heat_mat,
  name = "Mean expression",
  top_annotation = col_annot,
  row_split = ct_map$component,
  column_title = "Mean expression of 53 component-target pairs across cell types",
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,
  heatmap_legend_param = list(title = "Mean expr",
                              at = c(0, 0.25, 0.5, 0.75, 1),
                              labels = c("0", "0.25", "0.5", "0.75", "1")),
  use_raster = FALSE
)
pdf(file.path(dir_fig, "target_celltype_heatmap.pdf"), width = 10, height = 12)
draw(ht, heatmap_legend_side = "right")
dev.off()
png(file.path(dir_fig, "target_celltype_heatmap.png"), width = 2600, height = 3200, res = 300)
draw(ht, heatmap_legend_side = "right")
dev.off()
cat("图 1 完成: target_celltype_heatmap\n")

# ============================================================================
# 图 2: 53 靶点在细胞类型上的映射点图 (按成分分面)
# ============================================================================
dot_df <- data.frame(
  target = ct_map$target_gene,
  component = ct_map$component,
  cell_type = ct_map$mapped_entity,
  score = ct_map$score,
  stringsAsFactors = FALSE
)
dot_df$target <- factor(dot_df$target, levels = unique(dot_df$target))
dot_df$cell_type <- factor(dot_df$cell_type, levels = cell_types)

p_dot <- ggplot(dot_df, aes(x = cell_type, y = target,
                            colour = component, size = score)) +
  geom_point(alpha = 0.9) +
  facet_wrap(~component, scales = "free_y", nrow = 1) +
  scale_colour_manual(values = comp_colors, name = "Component") +
  scale_size_continuous(range = c(3, 10), name = "Score") +
  scale_x_discrete(expand = expansion(mult = 0.15)) +
  theme_bw(base_size = 11) +
  theme(
    panel_grid.x = element_blank(),
    panel_grid.y = element_blank(),
    strip.background = element_rect(fill = "grey92", colour = "grey70"),
    legend.position = "bottom"
  ) +
  labs(title = "Cell-type distribution of 53 component-target mappings",
       x = "Cell type", y = "Target gene")

ggsave(file.path(dir_fig, "target_celltype_dotplot.pdf"), p_dot,
       width = 12, height = 6, limitsize = FALSE)
ggsave(file.path(dir_fig, "target_celltype_dotplot.png"), p_dot,
       width = 12, height = 6, dpi = 300, limitsize = FALSE)
cat("图 2 完成: target_celltype_dotplot\n")

# ============================================================================
# 图 3: 23 个靶点 × 12 hdWGCNA 模块 kME 热图
# ============================================================================
modules <- readRDS(file.path(dir_res, "hdwgcna_modules.rds"))
mod_names <- unique(modules[, 2])
kme_cols <- paste0("kME_", mod_names)
kme_mat <- as.matrix(modules[unique_targets, kme_cols])
rownames(kme_mat) <- unique_targets
# 处理 NA/NaN/Inf, 避免聚类失败
kme_mat[!is.finite(kme_mat)] <- 0
cat("kME 矩阵中无效值已替换为 0, 维度:", dim(kme_mat), "\n")

# 行标注: 哪些成分包含该靶点
gene_comp <- mapping[mapping$mapping_type == "gene_to_celltype", ]
gene_comp_list <- split(gene_comp$component, gene_comp$target_gene)
gene_comp_labels <- sapply(unique_targets, function(g) {
  if (g %in% names(gene_comp_list) && length(gene_comp_list[[g]]) > 0) {
    paste(unique(as.character(gene_comp_list[[g]])), collapse = ", ")
  } else {
    "-"
  }
})
# 按首个成分着色
first_comp_color <- sapply(gene_comp_labels, function(l) {
  if (l == "-") return("#DDDDDD")
  first <- strsplit(l, ", ")[[1]][1]
  comp_colors[first]
})
row_annot <- rowAnnotation(
  Components = gene_comp_labels,
  col = list(Components = setNames(first_comp_color, gene_comp_labels)),
  show_legend = FALSE
)

ht2 <- Heatmap(
  kme_mat,
  name = "kME",
  top_annotation = HeatmapAnnotation(Module = mod_names,
                                     col = list(Module = setNames(hcl.colors(length(mod_names), "RdYlBu"), mod_names))),
  left_annotation = row_annot,
  column_title = "hdWGCNA module membership (kME) of 23 perilla targets",
  column_names_rot = 45,
  column_names_gp = gpar(fontsize = 9),
  heatmap_legend_param = list(title = "kME",
                              at = c(-0.2, 0, 0.2, 0.4, 0.6),
                              labels = c("-0.2", "0", "0.2", "0.4", "0.6"))
)
pdf(file.path(dir_fig, "target_module_kme_heatmap.pdf"), width = 9, height = 10)
draw(ht2, heatmap_legend_side = "right")
dev.off()
png(file.path(dir_fig, "target_module_kme_heatmap.png"), width = 2400, height = 2700, res = 300)
draw(ht2, heatmap_legend_side = "right")
dev.off()
cat("图 3 完成: target_module_kme_heatmap\n")

# ============================================================================
# 图 4: 8 条 gene_to_module 映射条形图
# ============================================================================
mod_map <- mapping[mapping$mapping_type == "gene_to_module", ]
mod_map$component <- factor(mod_map$component, levels = comp_order)
mod_map <- mod_map[order(mod_map$mapped_entity, mod_map$component), ]

p_mod <- ggplot(mod_map, aes(x = mapped_entity, y = score, fill = component)) +
  geom_col(width = 0.7, colour = "white") +
  geom_text(aes(label = sprintf("%s\n(%s)", target_gene,
                               c("luteolin", "rosmarinic acid", "perilla aldehyde",
                                 "apigenin", "perilla ketone")[as.numeric(component)])),
            position = position_stack(vjust = 0.5), size = 3.5) +
  scale_fill_manual(values = comp_colors, name = "Component") +
  scale_y_continuous(expand = expansion(mult = c(0.1, 0.15))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Target genes mapped to hdWGCNA co-expression modules",
       x = "Module", y = "Module membership score")

ggsave(file.path(dir_fig, "target_module_barplot.pdf"), p_mod,
       width = 8, height = 6, limitsize = FALSE)
ggsave(file.path(dir_fig, "target_module_barplot.png"), p_mod,
       width = 8, height = 6, dpi = 300, limitsize = FALSE)
cat("图 4 完成: target_module_barplot\n")

# ============================================================================
# 图 5: 总览堆叠条形图 — 53 靶点在细胞类型上的分布 (按成分)
# ============================================================================
ct_types_order <- sort(table(ct_map$mapped_entity), decreasing = TRUE)
ct_types_order <- names(ct_types_order)
dot_df$cell_type <- factor(dot_df$cell_type, levels = ct_types_order)
dot_df$component <- factor(dot_df$component, levels = comp_order)

p_ov <- ggplot(dot_df, aes(x = component, y = target, fill = cell_type)) +
  geom_tile(colour = "white", linewidth = 0.3) +
  scale_fill_brewer(palette = "Set2", name = "Cell type") +
  scale_x_discrete(expand = expansion(mult = 0.1)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Distribution of 53 component-target pairs across cell types",
       x = "Component", y = "Target gene")

ggsave(file.path(dir_fig, "target_distribution_overview.pdf"), p_ov,
       width = 8, height = 12, limitsize = FALSE)
ggsave(file.path(dir_fig, "target_distribution_overview.png"), p_ov,
       width = 8, height = 12, dpi = 300, limitsize = FALSE)
cat("图 5 完成: target_distribution_overview\n")

cat("\nTask #52 全部完成。\n")
