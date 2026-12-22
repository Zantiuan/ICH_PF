# 安装 monocle3、hdWGCNA、SCENIC —— 详细日志版
# 日志同时写入文件，便于排查
log_file <- "E:/ich_rehab_sc/tmp/install_pkgs.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

log("==== 安装开始 ====")
log("R 版本:", R.version.string)
log("libPaths:", .libPaths())
log("BiocManager 版本:", as.character(BiocManager::version()))

install_one <- function(pkg) {
  log(sprintf("\n==== 安装 %s ====", pkg))
  res <- tryCatch({
    BiocManager::install(pkg, update = FALSE, ask = FALSE,
                        dependencies = c("Depends", "Imports", "LinkingTo"))
    "OK"
  }, error = function(e) paste("ERROR:", conditionMessage(e)),
     warning = function(w) paste("WARNING:", conditionMessage(w)))
  log("结果:", res)
  log(sprintf("requireNamespace(%s) = %s", pkg, requireNamespace(pkg, quietly = TRUE)))
  invisible(res)
}

install_one("SCENIC")
install_one("hdWGCNA")
install_one("monocle3")

log("\n==== 最终检查 ====")
for (p in c("SCENIC", "hdWGCNA", "monocle3")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
log("==== 安装结束 ====")
close(log_con)
