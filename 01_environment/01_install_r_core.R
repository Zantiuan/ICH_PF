# ============================================================
# 脑出血恢复期单细胞项目 —— R 核心包安装（装到 E 盘）
# 运行: "/d/Program Files/R/R-4.3.3/bin/Rscript.exe" scripts/01_install_r_core.R
# 所有包装到 E:/Rlibs/R-4.3.3，D 盘原有 490 个包保持可见
# ============================================================
LIB <- "E:/Rlibs/R-4.3.3"
dir.create(LIB, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(LIB, .libPaths()))

cat("=== 库路径（E盘优先，D盘原有库在后）===\n")
print(.libPaths())
cat("=== R 版本 ===\n", R.version.string, "\n\n")

options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(Ncpus = 4)
# 关键: 本机 Rtools43 装在带空格的 D:\Program Files\,源码编译会因 include 路径被截断而失败。
# 一律强制装 Windows 二进制包(type="binary"),绕开编译。若某包无 binary 需另行处理。
options(pkgType = "binary")

pkgs <- c(
  "shadowtext",   # 补 clusterProfiler 缺失依赖
  "Seurat",       # 单细胞核心（自动带 SeuratObject）
  "harmony",      # 批次整合
  "patchwork"     # 多图拼版
)

for (p in pkgs) {
  if (requireNamespace(p, quietly = TRUE)) {
    cat(sprintf("[SKIP]     %-18s 已装 %s\n", p, as.character(packageVersion(p))))
  } else {
    cat(sprintf("[INSTALL]  %s ...\n", p))
    ok <- tryCatch({
      install.packages(p, lib = LIB, dependencies = NA)
      requireNamespace(p, quietly = TRUE)
    }, error = function(e) {
      cat(sprintf("[ERROR]    %s: %s\n", p, conditionMessage(e)))
      FALSE
    })
    cat(sprintf("[%s] %s\n", if (isTRUE(ok)) "DONE  " else "FAILED", p))
  }
}

cat("\n=== 安装后核对 ===\n")
for (p in c("shadowtext", "Seurat", "SeuratObject", "harmony", "clusterProfiler")) {
  cat(sprintf("%-18s %s\n", p,
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "缺失"))
}
cat("\n完成。\n")
