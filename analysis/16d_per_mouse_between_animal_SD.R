# ============================================================
# 任务 #90（方案二）：补报告每只鼠取值与动物间标准差
#
# 背景：3.6 混合模型 phase 与 mouse 随机截距完全混叠（每鼠仅一个
#   时间点取材），时间比较本质为动物间比较。方案二：保留模型，
#   但补报告每只鼠的表达取值与动物间标准差，让读者自行判断。
#
# 输出：
#   results/per_mouse_target_expression.csv   每基因 × 每鼠表达（脑区均值）
#   results/between_animal_SD.csv            每基因 × 每 phase 动物间 SD
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)

dir_res <- "E:/ich_rehab_sc/results"

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8",
             "Mapk14","Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1",
             "Hmox1","Hif1a","Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

cat("加载注释后对象...\n")
obj <- readRDS(file.path(dir_res, "ich_integrated_annotated.rds"))
data_layer <- GetAssayData(obj, assay = "RNA", layer = "data")

cids       <- colnames(obj)
sample_tech <- sub("_CELL.*$", "", cids)
bio_unit   <- sub("_[123]$", "", sample_tech)

# ---- 解析 timepoint / mouse / region ----
tp     <- sub("_.*$", "", bio_unit)
rest   <- sub("^[^_]+_", "", bio_unit)
mouse  <- sub("[^0-9].*$", "", rest)
region <- sub("^[^0-9]*[0-9]+", "", rest)

phase <- ifelse(tp %in% c("D1", "D3"), "acute",
            ifelse(tp %in% c("D14", "D28"), "recovery",
            ifelse(tp == "D7", "intermediate", "naive")))

cat("生物学单位:", length(unique(bio_unit)),
    " 鼠数:", length(unique(mouse)),
    " 时间点:", paste(sort(unique(tp)), collapse=","), "\n")
cat("鼠清单（时间点:鼠号）:",
    paste(sprintf("%s:%s", tp[match(sort(unique(mouse)), mouse)],
                  sort(unique(mouse))), collapse="  "), "\n")

# ---- 逐基因：生物单位表达 → 每鼠表达 ----
df_list <- list()
for (g in targets) {
  if (!g %in% rownames(data_layer)) {
    cat("跳过（不在矩阵）:", g, "\n"); next
  }
  g_expr <- as.numeric(data_layer[g, ])
  # 生物单位层级（技术重复取均值，脑区各自成单位）
  bu_vals <- sapply(unique(bio_unit), function(bu) {
    idx <- which(bio_unit == bu)
    mean(g_expr[idx])
  })
  bu_df <- data.frame(bu = unique(bio_unit),
                      mouse = mouse[match(unique(bio_unit), bio_unit)],
                      region = region[match(unique(bio_unit), bio_unit)],
                      tp = tp[match(unique(bio_unit), bio_unit)],
                      phase = phase[match(unique(bio_unit), bio_unit)],
                      expr = bu_vals, stringsAsFactors = FALSE)
  # 每鼠表达 = 该鼠两个脑区生物单位的均值
  mouse_df <- aggregate(expr ~ mouse + tp + phase, data = bu_df, FUN = mean)
  mouse_df$gene <- g
  df_list[[g]] <- mouse_df
  cat("  ", g, " 鼠数 =", nrow(mouse_df), "\n")
}

per_mouse <- do.call(rbind, df_list)
rownames(per_mouse) <- NULL
per_mouse <- per_mouse[order(per_mouse$gene, per_mouse$phase, per_mouse$tp, per_mouse$mouse), ]
write.csv(per_mouse, file.path(dir_res, "per_mouse_target_expression.csv"),
          row.names = FALSE)

# ---- 动物间 SD（每个 phase 内，跨鼠的 SD）----
sd_rows <- list()
for (g in names(df_list)) {
  dg <- df_list[[g]]
  for (ph in unique(dg$phase)) {
    sub <- dg[dg$phase == ph, ]
    if (nrow(sub) >= 2) {
      sd_rows[[length(sd_rows) + 1]] <- data.frame(
        gene = g, phase = ph, n_mice = nrow(sub),
        mouse_mean_mean = mean(sub$expr),
        mouse_SD = sd(sub$expr),
        mouse_values = paste(sprintf("%.3f", sub$expr), collapse = "; "),
        mouse_ids = paste(sub$mouse, collapse = ";"),
        stringsAsFactors = FALSE)
    }
  }
}
sd_df <- do.call(rbind, sd_rows)
sd_df <- sd_df[order(sd_df$gene, sd_df$phase), ]
write.csv(sd_df, file.path(dir_res, "between_animal_SD.csv"), row.names = FALSE)

cat("\n=== 动物间标准差（acute 与 recovery，23 靶基因）===\n")
cat(sprintf("%-8s %-10s %4s %10s %10s\n", "gene", "phase", "n", "mean", "SD"))
for (i in seq_len(nrow(sd_df))) {
  if (sd_df$phase[i] %in% c("acute", "recovery")) {
    cat(sprintf("%-8s %-10s %4d %10.3f %10.3f\n",
                sd_df$gene[i], sd_df$phase[i], sd_df$n_mice[i],
                sd_df$mouse_mean_mean[i], sd_df$mouse_SD[i]))
  }
}

# ---- 与混合模型阶段差值对照：SD 相对阶段差值的比例 ----
m1 <- read.csv(file.path(dir_res, "temporal_mixed_models.csv"), stringsAsFactors = FALSE)
cat("\n=== 阶段差值（recovery-acute）与动物间 SD 对照 ===\n")
cat(sprintf("%-8s %10s %10s %10s %8s\n", "gene", "delta", "SD_acute", "SD_rec", "SD/|d|"))
for (g in m1$gene) {
  dr <- m1$rec_est[m1$gene == g]
  sa <- sd_df$mouse_SD[sd_df$gene == g & sd_df$phase == "acute"]
  sr <- sd_df$mouse_SD[sd_df$gene == g & sd_df$phase == "recovery"]
  if (!is.na(dr) && !is.na(sa) && !is.na(sr)) {
    cat(sprintf("%-8s %10.3f %10.3f %10.3f %8.2f\n", g, dr, sa, sr, mean(sa, sr)/abs(dr)))
  } else {
    cat(sprintf("%-8s  数据不全\n", g))
  }
}

cat("\n每鼠取值与动物间 SD 分析完成。\n")
