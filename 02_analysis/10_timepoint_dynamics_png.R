# 生成时间动态图 PNG 版本（供 docx 嵌入），口径与 10_timepoint_target_dynamics.R 一致
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat); library(dplyr); library(ggplot2); library(tidyr)

dir_out <- "E:/ich_rehab_sc/results"
dir_fig <- "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/output/0f1ee1c6-74d5-462f-a7cf-3ec75b5ce76f/stage2/figures"

obj <- readRDS(file.path(dir_out, "ich_integrated_annotated.rds"))
targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8","Mapk14",
             "Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1","Hmox1","Hif1a",
             "Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")
targets_in_obj <- intersect(targets, rownames(obj))
tp_order <- c("Navie","D1","D3","D7","D14","D28")
# Upstream metadata stores the naive baseline as "Navie"; keep the data key unchanged
# and only relabel the displayed axis/legend to the standard spelling "Naive".
tp_display <- c(Navie = "Naive", D1 = "D1", D3 = "D3", D7 = "D7", D14 = "D14", D28 = "D28")
expr_mat <- GetAssayData(obj, assay = "RNA", layer = "data")[targets_in_obj, ]
cell_ids <- colnames(expr_mat)
tp_vec <- obj$timepoint[cell_ids]

gene_means <- function(cells) {
  if (length(cells) == 0) return(setNames(rep(NA_real_, nrow(expr_mat)), rownames(expr_mat)))
  m <- as.matrix(expr_mat[, cells, drop = FALSE]); rowMeans(m)
}
agg_all <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = length(tp_order),
                  dimnames = list(rownames(expr_mat), tp_order))
for (tp in tp_order) agg_all[, tp] <- gene_means(cell_ids[tp_vec == tp])
agg_all_df <- as.data.frame(agg_all); colnames(agg_all_df) <- tp_order

gene_groups <- list(
  "Inflammation/Apoptosis" = c("Nfkb1","Ptgs2","Bax","Casp3","Mmp9","Trp53"),
  "Antioxidant/Repair"     = c("Hmox1","Nqo1","Sod1","Sod2","Cat","Gpx1"),
  "Signaling"              = c("Mapk1","Mapk8","Mapk14","Akt1","Mtor","Bcl2"),
  "Vascular/Other"         = c("Hif1a","Vegfa","Pparg","Cdkn1a","Casp8")
)
png(file.path(dir_fig, "target_timepoint_dynamics.png"), width = 2000, height = 1300, res = 200)
for (g in names(gene_groups)) {
  genes_g <- intersect(gene_groups[[g]], rownames(agg_all_df))
  if (length(genes_g) == 0) next
  sub <- agg_all_df[genes_g, , drop = FALSE]
  long <- as.data.frame(sub); long$gene <- rownames(long)
  long <- tidyr::pivot_longer(long, cols = tp_order, names_to = "timepoint", values_to = "mean_expr")
  long$timepoint <- factor(long$timepoint, levels = tp_order, labels = tp_display[tp_order])
  p <- ggplot(long, aes(x = timepoint, y = mean_expr, color = gene)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.6) +
    geom_text(aes(label = gene), vjust = -0.6, size = 2.4, show.legend = FALSE) +
    labs(title = g, x = NULL, y = "Mean expression (log-norm)") +
    theme(plot.title = element_text(face = "bold", size = 11))
  print(p)
}
dev.off()
cat("PNG 时间动态图已生成\n")
