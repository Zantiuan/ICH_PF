# 安装 monocle3、hdWGCNA、SCENIC（Bioconductor 3.18, R 4.3.3）
options(repos = c(
  CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/",
  BioC = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor"
))
# 确保写入 E:/R_libs
.libPaths(c("E:/R_libs", .libPaths()))

cat("Bioconductor version:", as.character(BiocManager::version()), "\n")

install_one <- function(pkg) {
  cat("\n========== 安装", pkg, "==========\n")
  ok <- tryCatch({
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
    TRUE
  }, error = function(e) {
    cat("  [ERROR]", conditionMessage(e), "\n")
    FALSE
  }, warning = function(w) {
    cat("  [WARNING]", conditionMessage(w), "\n")
    requireNamespace(pkg, quietly = TRUE)
  })
  cat("  requireNamespace(", pkg, ") =", requireNamespace(pkg, quietly = TRUE), "\n")
  ok
}

# 先装依赖较少的纯 R 包，再装有编译代码的
install_one("SCENIC")
install_one("hdWGCNA")
install_one("monocle3")

cat("\n========== 最终检查 ==========\n")
for (p in c("SCENIC", "hdWGCNA", "monocle3")) {
  cat(p, "=", requireNamespace(p, quietly = TRUE), "\n")
}
