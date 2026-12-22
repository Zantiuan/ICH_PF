# ============================================================
# 3.6 时间趋势混合模型分析
#
# 按新口径（技术重复取均值，24 个生物学单位）对 23 个靶基因：
#   模型1 阶段对比：lme(expression ~ phase, random = ~1 | mouse)
#           phase 参考水平 = acute，recovery 系数即恢复期-急性期差值
#   模型2 时间趋势：lme(expression ~ days, random = ~1 | mouse)
#           days 为损伤天数连续变量（Naive=0, D1=1, D3=3, D7=7, D14=14, D28=28）
#
# 输出：results/temporal_mixed_models.csv
# ============================================================
.libPaths(c("E:/R_libs", .libPaths()))
library(Seurat)
library(nlme)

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
tech_rep   <- sub("^.*_", "", sample_tech)

# ---- 解析 timepoint / mouse / region ----
tp     <- sub("_.*$", "", bio_unit)                       # D14 / Navie
rest   <- sub("^[^_]+_", "", bio_unit)                    # 1p
mouse  <- sub("[^0-9].*$", "", rest)                      # 1
region <- sub("^[0-9]+", "", rest)                        # p

days_map <- c(Navie = 0, D1 = 1, D3 = 3, D7 = 7, D14 = 14, D28 = 28)
days <- unname(days_map[tp])
phase <- ifelse(tp %in% c("D1", "D3"), "acute",
            ifelse(tp %in% c("D14", "D28"), "recovery",
            ifelse(tp == "D7", "intermediate", "naive")))

cat("生物学单位:", length(unique(bio_unit)),
    " 鼠:", paste(sort(unique(mouse)), collapse=","),
    " 时间点:", paste(sort(unique(tp)), collapse=","), "\n")

# ---- 逐基因构建生物学单位层级表达（技术重复取均值）----
cat("\n构建生物学单位层级表达（技术重复取均值）...\n")
df_list <- list()
for (g in targets) {
  if (!g %in% rownames(data_layer)) {
    cat("跳过（不在矩阵）:", g, "\n"); next
  }
  g_expr <- as.numeric(data_layer[g, ])
  vals <- sapply(unique(bio_unit), function(bu) {
    idx <- which(bio_unit == bu)
    tm <- sapply(unique(tech_rep[idx]), function(t) {
      mean(g_expr[idx[tech_rep[idx] == t]])
    })
    mean(tm)
  })
  df_list[[g]] <- data.frame(
    gene = g, bu = unique(bio_unit), mouse = mouse[match(unique(bio_unit), bio_unit)],
    region = region[match(unique(bio_unit), bio_unit)],
    tp = tp[match(unique(bio_unit), bio_unit)],
    days = days[match(unique(bio_unit), bio_unit)],
    phase = factor(phase[match(unique(bio_unit), bio_unit)],
                   levels = c("acute", "intermediate", "naive", "recovery")),
    expression = vals, stringsAsFactors = FALSE
  )
  cat("  ", g, " n =", length(vals), "\n")
}

# ---- 拟合混合模型 ----
cat("\n拟合混合模型...\n")
res_rows <- list()
for (g in names(df_list)) {
  dg <- df_list[[g]]
  # 模型1：阶段对比
  fit1 <- tryCatch({
    lme(expression ~ phase, random = ~1 | mouse, data = dg,
        method = "ML", control = lmeControl(opt = "optim"))
  }, error = function(e) NULL, warning = function(w) NULL)
  # 模型2：时间趋势
  fit2 <- tryCatch({
    lme(expression ~ days, random = ~1 | mouse, data = dg,
        method = "ML", control = lmeControl(opt = "optim"))
  }, error = function(e) NULL, warning = function(w) NULL)

  rec <- data.frame(gene = g,
    # 阶段对比（recovery - acute）
    rec_est = NA_real_, rec_t = NA_real_, rec_p = NA_real_,
    # 时间趋势
    slope = NA_real_, slope_t = NA_real_, slope_p = NA_real_,
    stringsAsFactors = FALSE)
  if (!is.null(fit1)) {
    tt1 <- summary(fit1)$tTable
    rr1 <- grep("recovery", rownames(tt1), value = TRUE)
    if (length(rr1) > 0) {
      rec$rec_est <- unname(tt1[rr1[1], "Value"])
      rec$rec_t   <- unname(tt1[rr1[1], "t-value"])
      rec$rec_p   <- unname(tt1[rr1[1], "p-value"])
    } else {
      cat("  [调试]", g, "tTable 行名:", paste(rownames(tt1), collapse=","), "\n")
    }
  }
  if (!is.null(fit2)) {
    tt2 <- summary(fit2)$tTable
    rd <- grep("^days$", rownames(tt2), value = TRUE)
    if (length(rd) > 0) {
      rec$slope   <- unname(tt2[rd[1], "Value"])
      rec$slope_t <- unname(tt2[rd[1], "t-value"])
      rec$slope_p <- unname(tt2[rd[1], "p-value"])
    }
  }
  res_rows[[length(res_rows) + 1]] <- rec
  cat(sprintf("  %-8s rec_est=%.4f P=%.4g | slope=%.5f P=%.4g\n",
              g, rec$rec_est, rec$rec_p, rec$slope, rec$slope_p))
}

res <- do.call(rbind, res_rows)
rownames(res) <- NULL
write.csv(res, file.path(dir_res, "temporal_mixed_models.csv"), row.names = FALSE)

cat("\n=== 汇总 ===\n")
cat("阶段对比（recovery - acute）显著 (P<0.05):",
    sum(res$rec_p < 0.05, na.rm = TRUE), "/", sum(!is.na(res$rec_p)), "\n")
cat("时间趋势（days 斜率）显著 (P<0.05):",
    sum(res$slope_p < 0.05, na.rm = TRUE), "/", sum(!is.na(res$slope_p)), "\n")
cat("混合模型分析完成。\n")
