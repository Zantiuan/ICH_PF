# ============================================================
# 兴奋性/抑制性神经元标记基因小提琴图（省内存版）
# 不复制全对象：FetchData 只提取标记基因，ggplot 手动分面绘制
# ============================================================
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "E:/ich_rehab_sc/figures"

cat("加载注释对象...\n")
obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
cat("已加载:", ncol(obj), "细胞,", nrow(obj), "基因\n")

# --- 三类神经元索引；x 轴标签与文档口径一致（Other_Neurons）---
neuron_cts <- c("Neurons", "Excitatory_Neurons", "Inhibitory_Neurons")
ct_all <- obj$cell_type
idx <- which(ct_all %in% neuron_cts)
ct_sub <- factor(ct_all[idx],
  levels   = c("Neurons", "Excitatory_Neurons", "Inhibitory_Neurons"),
  labels   = c("Other_Neurons", "Excitatory_Neurons", "Inhibitory_Neurons"))
cat("三类神经元核数:\n"); print(table(ct_sub))

avail <- rownames(obj)
exc_genes <- intersect(c("Slc17a7", "Rorb", "Cux1", "Satb2", "Bcl11b"), avail)
inh_genes <- intersect(c("Gad1", "Gad2", "Slc32a1", "Sst", "Pvalb", "Vgat"), avail)
cat("兴奋性标记可用:", paste(exc_genes, collapse = ", "), "\n")
cat("抑制性标记可用:", paste(inh_genes, collapse = ", "), "\n")

make_violin <- function(genes, outfile, title) {
  df <- FetchData(obj, vars = genes, cells = idx)
  # FetchData 行序不一定等于 idx 顺序，按行名对齐分组，避免标签错配
  ct_aligned <- ct_all[match(rownames(df), colnames(obj))]
  df$cell_type <- factor(ct_aligned,
    levels   = c("Neurons", "Excitatory_Neurons", "Inhibitory_Neurons"),
    labels   = c("Other_Neurons", "Excitatory_Neurons", "Inhibitory_Neurons"))
  df_long <- df %>% pivot_longer(-cell_type, names_to = "gene",
                                 values_to = "expression")
  cols <- c("Other_Neurons" = "#0072B2",
            "Excitatory_Neurons" = "#D55E00",
            "Inhibitory_Neurons" = "#009E73")
  p <- ggplot(df_long, aes(x = cell_type, y = expression, fill = cell_type)) +
    geom_violin(scale = "width", trim = FALSE, color = NA) +
    facet_wrap(~gene, scales = "free_y", ncol = 3) +
    scale_fill_manual(values = cols, name = NULL) +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none",
          strip.background = element_blank(),
          panel.grid.major.y = element_blank()) +
    labs(title = title, x = NULL, y = "Log-normalized expression")
  ggsave(outfile, plot = p, width = 13, height = 7, dpi = 150)
  cat("已保存:", outfile, "\n")
}

make_violin(exc_genes,
            file.path(dir_fig, "neuron_subtype_exc_markers_violin.png"),
            "Excitatory neuron marker genes")

make_violin(inh_genes,
            file.path(dir_fig, "neuron_subtype_inh_markers_violin.png"),
            "Inhibitory neuron marker genes")

cat("完成。\n")
print(list.files(dir_fig, pattern = "neuron_subtype.*violin.png",
                 full.names = TRUE))
