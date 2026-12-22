# 安装 hdWGCNA 依赖 + 重试 hdWGCNA + 官方源装 Slingshot/PAGA
log_file <- "E:/ich_rehab_sc/tmp/install_alt2.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(timeout = 600)
# CRAN 用清华（可用），BioC 用官方源
options(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")

# 1. 装 hdWGCNA 缺失依赖
log("==== 安装 GeneOverlap, tester (CRAN) ====")
for (p in c("GeneOverlap", "tester")) {
  r <- tryCatch({ install.packages(p, dependencies = c("Depends", "Imports")); "OK" },
                error = function(e) paste("ERROR:", conditionMessage(e)))
  log(p, ":", r, "requireNamespace=", requireNamespace(p, quietly = TRUE))
}

# 2. 重试 hdWGCNA (r-universe)
log("\n==== 重试 hdWGCNA (r-universe) ====")
r <- tryCatch({ install.packages("hdWGCNA", repos = "https://zaoqu-liu.r-universe.dev"); "OK" },
              error = function(e) paste("ERROR:", conditionMessage(e)))
log("hdWGCNA:", r, "requireNamespace=", requireNamespace("hdWGCNA", quietly = TRUE))

# 3. Slingshot/PAGA 用官方 BioC 源
log("\n==== 安装 Slingshot, PAGA (官方 BioC) ====")
options(BioC_mirror = "https://bioconductor.org")
r2 <- tryCatch({
  BiocManager::install(c("Slingshot", "PAGA"), update = FALSE, ask = FALSE,
                       dependencies = c("Depends", "Imports", "LinkingTo"))
  "OK"
}, error = function(e) paste("ERROR:", conditionMessage(e)))
log("Slingshot/PAGA:", r2)
log("Slingshot=", requireNamespace("Slingshot", quietly = TRUE),
    " PAGA=", requireNamespace("PAGA", quietly = TRUE))

# 4. 测试 hdWGCNA + Seurat v6 加载
log("\n==== 测试 hdWGCNA + Seurat v6 加载 ====")
test <- tryCatch({
  suppressMessages(library(Seurat))
  suppressMessages(library(hdWGCNA))
  log("Seurat:", as.character(packageVersion("Seurat")), " hdWGCNA:", as.character(packageVersion("hdWGCNA")))
  "LOAD_OK"
}, error = function(e) paste("LOAD_ERROR:", conditionMessage(e)))
log("加载测试:", test)

log("\n==== 最终检查 ====")
for (p in c("hdWGCNA", "Slingshot", "PAGA", "SCENIC", "WGCNA", "GeneOverlap", "tester")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
close(log_con)
