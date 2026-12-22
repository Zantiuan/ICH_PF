# ============================================================
# Graphical abstract：常规流程（左） vs 本框架（右），中间箭头标
# "same data, four claims refused"。输出 PNG 至 Zenodo 包 figures/。
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(ggplot2)

out_png <- "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/upload_package/zenodo/figures/graphical_abstract.png"

# 配色
left_fill   <- "#ececec"; left_line <- "#555555"
left_out_fill <- "#dcdcdc"
right_fill  <- "#d9ead3"; right_line <- "#38761d"
right_out_fill <- "#bce0a8"
arrow_col   <- "#c0392b"
header_left <- "#2c2c2c"; header_right <- "#1e5b12"

p <- ggplot(data.frame()) +
  theme_void() +
  theme(plot.margin = margin(8, 8, 8, 8)) +
  coord_cartesian(xlim = c(0, 12), ylim = c(1.2, 8.4))

# ---- 面板标题 ----
p <- p + annotate("text", x = 2.55, y = 8.05, label = "Conventional pipeline",
                  hjust = 0.5, size = 4.6, fontface = "bold", color = header_left)
p <- p + annotate("text", x = 9.45, y = 8.05, label = "This framework",
                  hjust = 0.5, size = 4.6, fontface = "bold", color = header_right)

# ---- 左侧：常规流程（3 步 + 输出）----
# 辅助：圆角不便，用矩形；居中 x = 2.55，宽 3.6，高 0.72
left_box <- function(y, label, fill = left_fill, line = left_line) {
  list(geom_rect = geom_rect(aes(xmin = 2.55 - 1.8, xmax = 2.55 + 1.8,
                                 ymin = y - 0.36, ymax = y + 0.36),
                             fill = fill, color = line, linewidth = 0.7),
       text = annotate("text", x = 2.55, y = y, label = label, hjust = 0.5,
                       size = 3.7, color = "#222222"))
}
p <- p + left_box(6.4, "Merged-cell ranking")
p <- p + left_box(5.1, "Forced assignment")
p <- p + left_box(3.8, "Pooled-cell enrichment")
p <- p + left_box(2.2, "Convergence reported", fill = left_out_fill, line = left_line)

# 左侧向下箭头
p <- p + geom_segment(aes(x = 2.55, y = 6.04, xend = 2.55, yend = 5.46),
                      color = left_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))
p <- p + geom_segment(aes(x = 2.55, y = 4.74, xend = 2.55, yend = 4.16),
                      color = left_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))
p <- p + geom_segment(aes(x = 2.55, y = 3.44, xend = 2.55, yend = 2.58),
                      color = left_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))

# ---- 右侧：本框架（3 步 + 输出）----
right_box <- function(y, label, fill = right_fill, line = right_line) {
  list(geom_rect = geom_rect(aes(xmin = 9.45 - 1.8, xmax = 9.45 + 1.8,
                                 ymin = y - 0.36, ymax = y + 0.36),
                             fill = fill, color = line, linewidth = 0.7),
       text = annotate("text", x = 9.45, y = y, label = label, hjust = 0.5,
                       size = 3.7, color = "#143d08"))
}
p <- p + right_box(6.4, "A priori scoring")
p <- p + right_box(5.1, "Unit-level inference")
p <- p + right_box(3.8, "Effect-size tiering")
p <- p + right_box(2.2, "Supported · Declined · Not evaluable", fill = right_out_fill, line = right_line)

p <- p + geom_segment(aes(x = 9.45, y = 6.04, xend = 9.45, yend = 5.46),
                      color = right_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))
p <- p + geom_segment(aes(x = 9.45, y = 4.74, xend = 9.45, yend = 4.16),
                      color = right_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))
p <- p + geom_segment(aes(x = 9.45, y = 3.44, xend = 9.45, yend = 2.58),
                      color = right_line, linewidth = 0.7, arrow = arrow(length = unit(0.22, "cm")))

# ---- 中间箭头：same data, four claims refused ----
p <- p + geom_segment(aes(x = 4.95, y = 4.5, xend = 7.05, yend = 4.5),
                      color = arrow_col, linewidth = 1.4, arrow = arrow(length = unit(0.35, "cm")))
p <- p + annotate("text", x = 6.0, y = 5.35, label = "same data,\nfour claims refused",
                  hjust = 0.5, vjust = 0.5, size = 3.5, fontface = "bold", color = arrow_col)
# 两侧小标注：同一输入
p <- p + annotate("text", x = 6.0, y = 3.95, label = "identical atlas,\nidentical targets",
                  hjust = 0.5, vjust = 0.5, size = 2.8, color = "#7a7a7a", fontface = "italic")

ggsave(out_png, p, width = 10, height = 6.2, dpi = 300, bg = "white")
cat("已保存:", out_png, "\n")
