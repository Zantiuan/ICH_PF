# 直接安装 Slingshot(BioC 3.18) + 尝试 hdWGCNA 依赖
log_file <- "E:/ich_rehab_sc/tmp/install_slingshot.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(timeout = 600)

# 显式仓库：CRAN 清华 + BioC 3.18 官方
repos <- c(
  CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/",
  BioC_bioc = "https://bioconductor.org/packages/3.18/bioc",
  BioC_ann = "https://bioconductor.org/packages/3.18/data/annotation",
  BioC_exp = "https://bioconductor.org/packages/3.18/data/experiment"
)
options(repos = repos)

# 1. Slingshot（关键：拟时序）
log("==== 安装 Slingshot (BioC 3.18 直接源) ====")
r <- tryCatch({
  install.packages("Slingshot", dependencies = c("Depends", "Imports", "LinkingTo"))
  "OK"
}, error = function(e) paste("ERROR:", conditionMessage(e)))
log("Slingshot:", r, "requireNamespace=", requireNamespace("Slingshot", quietly = TRUE))

# 2. hdWGCNA 依赖 GeneOverlap / tester (CRAN)
log("\n==== 安装 GeneOverlap, tester (CRAN) ====")
for (p in c("GeneOverlap", "tester")) {
  rr <- tryCatch({ install.packages(p, dependencies = c("Depends", "Imports")); "OK" },
                 error = function(e) paste("ERROR:", conditionMessage(e)))
  log(p, ":", rr, "requireNamespace=", requireNamespace(p, quietly = TRUE))
}

# 3. 若依赖齐了，重试 hdWGCNA
log("\n==== 重试 hdWGCNA ====")
if (requireNamespace("GeneOverlap", quietly = TRUE) && requireNamespace("tester", quietly = TRUE)) {
  r3 <- tryCatch({ install.packages("hdWGCNA", repos = "https://zaoqu-liu.r-universe.dev"); "OK" },
                 error = function(e) paste("ERROR:", conditionMessage(e)))
  log("hdWGCNA:", r3, "requireNamespace=", requireNamespace("hdWGCNA", quietly = TRUE))
} else {
  log("hdWGCNA 依赖不齐，跳过；Task#48 将使用 WGCNA")
}

log("\n==== 最终检查 ====")
for (p in c("Slingshot", "hdWGCNA", "GeneOverlap", "tester", "SCENIC", "WGCNA")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
close(log_con)
