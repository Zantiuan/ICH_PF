# 安装 hdWGCNA (r-universe) + Slingshot/PAGA (BioC) + 检测 monocle2
log_file <- "E:/ich_rehab_sc/tmp/install_alt.log"
log_con <- file(log_file, open = "wt")
log <- function(...) { s <- paste0(..., collapse = " "); cat(s, "\n"); write(s, file = log_con); flush(log_con) }

.libPaths(c("E:/R_libs", .libPaths()))
options(timeout = 600)
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
options(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/")

# 1. hdWGCNA 从 r-universe (Windows 二进制)
log("==== 安装 hdWGCNA (r-universe) ====")
res <- tryCatch({
  install.packages("hdWGCNA", repos = "https://zaoqu-liu.r-universe.dev")
  "OK"
}, error = function(e) paste("ERROR:", conditionMessage(e)))
log("hdWGCNA 安装:", res, "requireNamespace=", requireNamespace("hdWGCNA", quietly = TRUE))

# 2. 轨迹分析替代：Slingshot, PAGA (BioC 3.18 可用)
log("\n==== 安装 Slingshot, PAGA (BioC) ====")
res2 <- tryCatch({
  BiocManager::install(c("Slingshot", "PAGA"), update = FALSE, ask = FALSE,
                       dependencies = c("Depends", "Imports", "LinkingTo"))
  "OK"
}, error = function(e) paste("ERROR:", conditionMessage(e)))
log("Slingshot/PAGA 安装:", res2)
log("Slingshot=", requireNamespace("Slingshot", quietly = TRUE),
    " PAGA=", requireNamespace("PAGA", quietly = TRUE))

# 3. 检测 monocle (v2) 是否在 BioC 3.18 可用
log("\n==== 检测 monocle (v2) 可用性 ====")
log("monocle (v2) requireNamespace=", requireNamespace("monocle", quietly = TRUE))

# 4. 测试 hdWGCNA 能否在 Seurat v6 下加载
log("\n==== 测试 hdWGCNA + Seurat v6 加载 ====")
test <- tryCatch({
  suppressMessages(library(Seurat))
  suppressMessages(library(hdWGCNA))
  log("Seurat 版本:", as.character(packageVersion("Seurat")))
  log("hdWGCNA 版本:", as.character(packageVersion("hdWGCNA")))
  "LOAD_OK"
}, error = function(e) paste("LOAD_ERROR:", conditionMessage(e)))
log("加载测试:", test)

log("\n==== 最终检查 ====")
for (p in c("hdWGCNA", "Slingshot", "PAGA", "SCENIC", "WGCNA", "igraph")) {
  log(p, "=", requireNamespace(p, quietly = TRUE))
}
close(log_con)
