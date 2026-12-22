# 二进制仓库装 Slingshot + 验证 hdWGCNA/Seurat 加载
log_file <- "E:/ich_rehab_sc/tmp/install_slingshot_bin.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(timeout = 600)

# Windows 二进制仓库（R 4.3）+ 源仓库兜底
repos <- c(
  CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/",
  BioC_bioc_bin = "https://bioconductor.org/packages/3.18/bioc/bin/windows/contrib/4.3",
  BioC_ann_bin = "https://bioconductor.org/packages/3.18/data/annotation/bin/windows/contrib/4.3",
  BioC_exp_bin = "https://bioconductor.org/packages/3.18/data/experiment/bin/windows/contrib/4.3",
  BioC_bioc = "https://bioconductor.org/packages/3.18/bioc"
)
options(repos = repos)

# 1. Slingshot 二进制
log("==== 安装 Slingshot (Windows 二进制仓库) ====")
r <- tryCatch({ install.packages("Slingshot"); "OK" },
              error = function(e) paste("ERROR:", conditionMessage(e)))
log("Slingshot:", r, "requireNamespace=", requireNamespace("Slingshot", quietly = TRUE))

# 若仍失败，试 r-universe / GitHub
if (!requireNamespace("Slingshot", quietly = TRUE)) {
  log("二进制未成功，尝试 GitHub kstreet13/slingshot ...")
  if (!requireNamespace("devtools", quietly = TRUE)) install.packages("devtools")
  r2 <- tryCatch({
    devtools::install_github("kstreet13/slingshot")
    "OK"
  }, error = function(e) paste("ERROR:", conditionMessage(e)))
  log("GitHub Slingshot:", r2, "requireNamespace=", requireNamespace("Slingshot", quietly = TRUE))
}

# 2. 验证 hdWGCNA + Seurat v6 加载
log("\n==== 验证 hdWGCNA + Seurat v6 加载 ====")
test <- tryCatch({
  suppressMessages(library(Seurat))
  suppressMessages(library(hdWGCNA))
  log("Seurat:", as.character(packageVersion("Seurat")),
      " hdWGCNA:", as.character(packageVersion("hdWGCNA")))
  # 检查关键函数是否存在
  log("SetupForWGCNA:", exists("SetupForWGCNA", where=asNamespace("hdWGCNA")),
      " MetacellsByGroups:", exists("MetacellsByGroups", where=asNamespace("hdWGCNA")))
  "LOAD_OK"
}, error = function(e) paste("LOAD_ERROR:", conditionMessage(e)))
log("加载测试:", test)

log("\n==== 最终检查 ====")
for (p in c("Slingshot", "hdWGCNA", "SCENIC", "WGCNA")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
close(log_con)
