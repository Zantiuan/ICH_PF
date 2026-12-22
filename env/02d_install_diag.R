# 诊断式安装 monocle3 和 hdWGCNA，捕获详细错误
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(Ncpus = 4)
LIB <- "E:/Rlibs/R-4.3.3"

# --- monocle3 ---
if (!requireNamespace("monocle3", quietly = TRUE)) {
  cat(">>> 安装 monocle3 (Bioconductor)...\n")
  res <- tryCatch(
    BiocManager::install("monocle3", lib = LIB, update = FALSE, ask = FALSE, quiet = TRUE),
    error = function(e) cat("  错误:", conditionMessage(e), "\n")
  )
  cat("  monocle3 结果:", if (requireNamespace("monocle3", quietly = TRUE)) "成功" else "失败", "\n")
} else {
  cat("已有 monocle3\n")
}

# --- hdWGCNA ---
if (!requireNamespace("hdWGCNA", quietly = TRUE)) {
  cat(">>> 安装 hdWGCNA (GitHub)...\n")
  res <- tryCatch(
    remotes::install_github("Hortonworks/hdWGCNA", lib = LIB, upgrade = "never", quiet = TRUE),
    error = function(e) cat("  错误:", conditionMessage(e), "\n")
  )
  cat("  hdWGCNA 结果:", if (requireNamespace("hdWGCNA", quietly = TRUE)) "成功" else "失败", "\n")
} else {
  cat("已有 hdWGCNA\n")
}

cat("\n=== 核对 ===\n")
for (p in c("monocle3", "hdWGCNA")) {
  cat(sprintf("%-10s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "缺失"))
}
