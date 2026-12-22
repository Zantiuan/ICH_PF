# 安装 monocle3 和 hdWGCNA
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))

cat("=== 安装 monocle3 ===\n")
tryCatch({
  BiocManager::install("monocle3", ask = FALSE, update = FALSE)
  cat("monocle3 安装成功\n")
}, error = function(e) {
  cat("monocle3 安装失败:", conditionMessage(e), "\n")
})

cat("=== 安装 hdWGCNA ===\n")
tryCatch({
  BiocManager::install("hdWGCNA", ask = FALSE, update = FALSE)
  cat("hdWGCNA 安装成功\n")
}, error = function(e) {
  cat("hdWGCNA 安装失败:", conditionMessage(e), "\n")
})

cat("=== 验证 ===\n")
cat("monocle3:", requireNamespace("monocle3", quietly = TRUE), "\n")
cat("hdWGCNA:", requireNamespace("hdWGCNA", quietly = TRUE), "\n")
