# ============================================================
# 安装 CRAN 之外的单细胞分析包：
#   - monocle3, RcisTarget : Bioconductor
#   - SCENIC, hdWGCNA      : GitHub
# 全部装到 E 盘库
# ============================================================
.libPaths(c("E:/Rlibs/R-4.3.3", .libPaths()))
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(Ncpus = 4)
LIB <- "E:/Rlibs/R-4.3.3"

# --- 先确保 remotes / BiocManager 可用（CRAN 包）---
for (p in c("remotes", "BiocManager")) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(">>> 安装 CRAN 依赖:", p, "\n")
    install.packages(p, lib = LIB)
  } else {
    cat("已有:", p, as.character(packageVersion(p)), "\n")
  }
}

# --- Bioconductor 包 ---
bioc_pkgs <- c("monocle3", "RcisTarget")
for (p in bioc_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) {
    cat(">>> BiocManager 安装:", p, "\n")
    try(BiocManager::install(p, lib = LIB, update = FALSE, ask = FALSE), silent = TRUE)
    cat("    结果:", if (requireNamespace(p, quietly = TRUE)) "成功" else "失败", "\n")
  } else {
    cat("已有:", p, as.character(packageVersion(p)), "\n")
  }
}

# --- GitHub 包 ---
gh_pkgs <- list(
  SCENIC     = "AertsLab/SCENIC",
  hdWGCNA    = "Hortonworks/hdWGCNA"
)
for (nm in names(gh_pkgs)) {
  repo <- gh_pkgs[[nm]]
  if (!requireNamespace(nm, quietly = TRUE)) {
    cat(">>> GitHub 安装:", nm, "<-", repo, "\n")
    try(remotes::install_github(repo, lib = LIB, upgrade = "never"), silent = TRUE)
    cat("    结果:", if (requireNamespace(nm, quietly = TRUE)) "成功" else "失败", "\n")
  } else {
    cat("已有:", nm, as.character(packageVersion(nm)), "\n")
  }
}

# --- 最终核对 ---
cat("\n=== 最终核对 ===\n")
target <- c("Harmony", "SCENIC", "RcisTarget", "monocle3", "hdWGCNA", "remotes", "BiocManager")
for (p in target) {
  cat(sprintf("%-14s %s\n", p,
              if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "缺失"))
}
