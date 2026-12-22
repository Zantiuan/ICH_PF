options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))
options(Ncpus = 4)

cat("=== 尝试安装 monocle3 ===\n")
result_monocle <- tryCatch({
  BiocManager::install("monocle3", ask = FALSE, update = FALSE, verbose = TRUE)
  TRUE
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n")
  FALSE
}, warning = function(w) {
  cat("WARNING:", conditionMessage(w), "\n")
  FALSE
})
cat("monocle3 安装结果:", result_monocle, "\n")

cat("\n=== 尝试安装 hdWGCNA ===\n")
result_hdwgcna <- tryCatch({
  BiocManager::install("hdWGCNA", ask = FALSE, update = FALSE, verbose = TRUE)
  TRUE
}, error = function(e) {
  cat("ERROR:", conditionMessage(e), "\n")
  FALSE
}, warning = function(w) {
  cat("WARNING:", conditionMessage(w), "\n")
  FALSE
})
cat("hdWGCNA 安装结果:", result_hdwgcna, "\n")

cat("\n=== 验证 ===\n")
cat("monocle3:", requireNamespace("monocle3", quietly = TRUE), "\n")
cat("hdWGCNA:", requireNamespace("hdWGCNA", quietly = TRUE), "\n")
