# 安装剩余的 monocle3 (Bioconductor) 和 hdWGCNA (GitHub)，捕获详细错误
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(Ncpus = 4)
LIB <- "E:/Rlibs/R-4.3.3"

# --- monocle3 (Bioconductor) ---
if (!requireNamespace("monocle3", quietly = TRUE)) {
  cat(">>> 安装 monocle3 (Bioconductor)...\n")
  res <- try(BiocManager::install("monocle3", lib = LIB, update = FALSE, ask = FALSE), silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("  monocle3 安装失败，错误信息:\n")
    cat(attr(res, "condition")$message, "\n")
  } else if (requireNamespace("monocle3", quietly = TRUE)) {
    cat("  monocle3 成功:", as.character(packageVersion("monocle3")), "\n")
  } else {
    cat("  monocle3 未成功\n")
  }
} else {
  cat("已有 monocle3\n")
}

# --- hdWGCNA (GitHub) ---
if (!requireNamespace("hdWGCNA", quietly = TRUE)) {
  cat(">>> 安装 hdWGCNA (GitHub Hortonworks/hdWGCNA)...\n")
  res <- try(remotes::install_github("Hortonworks/hdWGCNA", lib = LIB, upgrade = "never"), silent = TRUE)
  if (inherits(res, "try-error")) {
    cat("  hdWGCNA 安装失败，错误信息:\n")
    cat(attr(res, "condition")$message, "\n")
  } else if (requireNamespace("hdWGCNA", quietly = TRUE)) {
    cat("  hdWGCNA 成功:", as.character(packageVersion("hdWGCNA")), "\n")
  } else {
    cat("  hdWGCNA 未成功\n")
  }
} else {
  cat("已有 hdWGCNA\n")
}

cat("\n=== 核对 ===\n")
for (p in c("monocle3", "hdWGCNA")) {
  cat(sprintf("%-10s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "缺失"))
}
