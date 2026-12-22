# 安装单细胞分析所需的 R 包（安装到 E 盘库，二进制优先避免编译坑）
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(pkgType = "binary")
options(Ncpus = 4)

pkgs <- c("Harmony", "SCENIC", "RcisTarget", "monocle3", "hdWGCNA", "scim" )

for (p in pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(">>> 安装:", p, "\n")
    try(install.packages(p, lib = "E:/Rlibs/R-4.3.3", type = "binary"), silent = TRUE)
    if (requireNamespace(p, quietly = TRUE)) {
      cat("    OK:", p, as.character(packageVersion(p)), "\n")
    } else {
      cat("    失败(二进制), 尝试源码:", p, "\n")
      try(install.packages(p, lib = "E:/Rlibs/R-4.3.3"), silent = TRUE)
      cat("    结果:", if (requireNamespace(p, quietly = TRUE)) "成功" else "仍失败", "\n")
    }
  } else {
    cat("已有:", p, as.character(packageVersion(p)), "\n")
  }
}

cat("\n=== 最终核对 ===\n")
for (p in pkgs) cat(sprintf("%-12s %s\n", p, if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "缺失"))
