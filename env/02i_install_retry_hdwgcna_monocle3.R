# 重试安装 hdWGCNA 和 monocle3（带重试 + 镜像回退）
log_file <- "E:/ich_rehab_sc/tmp/install_retry.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(timeout = 600)

install_with_retry <- function(pkg, mirrors) {
  for (m in mirrors) {
    for (attempt in 1:3) {
      log(sprintf("\n[%s] 镜像=%s 第%d次尝试", pkg, m, attempt))
      # 设置镜像
      if (grepl("tuna", m)) {
        options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
        options(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")
      } else {
        options(BioC_mirror = "https://bioconductor.org")
        options(CRAN = "https://cloud.r-project.org")
      }
      res <- tryCatch({
        BiocManager::install(pkg, update = FALSE, ask = FALSE,
                             dependencies = c("Depends", "Imports", "LinkingTo"))
        "OK"
      }, error = function(e) paste("ERROR:", conditionMessage(e)),
         warning = function(w) paste("WARNING:", conditionMessage(w)))
      log("结果:", res)
      if (requireNamespace(pkg, quietly = TRUE)) {
        log(sprintf("%s 安装成功（镜像=%s 第%d次）", pkg, m, attempt))
        return(TRUE)
      }
      # 失败则短暂等待后重试（用系统 sleep 不可用，直接进入下次循环）
    }
  }
  log(sprintf("%s 所有尝试均失败", pkg))
  FALSE
}

mirrors <- c("tuna", "bioconductor")
install_with_retry("hdWGCNA", mirrors)
install_with_retry("monocle3", mirrors)

log("\n==== 最终检查 ====")
for (p in c("hdWGCNA", "monocle3", "SCENIC")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
close(log_con)
