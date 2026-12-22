#!/usr/bin/env Rscript
# 19_cmap_perilla_match.R —— 从 CMap tau 表中匹配紫苏成分连通性
base <- "E:/ich_rehab_sc"
res_dir <- file.path(base, "results")

df <- read.csv(file.path(res_dir, "cmap_pert_tau_all.csv"), stringsAsFactors = FALSE)
df$tau <- as.numeric(df$tau)
df$rank <- as.integer(df$rank)

# 紫苏成分 pert_id 映射（/perts 查询获得；rosmarinic acid 在 CMap 中名为 rosmarinic-acid）
perilla_perts <- data.frame(
  pert_id   = c("BRD-K05236810", "BRD-K12057390", "BRD-K01493881", "BRD-K20313525"),
  component = c("luteolin", "apigenin", "apigenin", "rosmarinic_acid"),
  stringsAsFactors = FALSE
)

rows <- list()
for (i in seq_len(nrow(perilla_perts))) {
  pid <- perilla_perts$pert_id[i]
  comp <- perilla_perts$component[i]
  m <- df[df$pert_id == pid, ]
  if (nrow(m) > 0) {
    tau <- m$tau[1]
    rank <- m$rank[1]
    pct <- mean(df$tau >= tau) * 100
    rows[[length(rows) + 1]] <- data.frame(
      component = comp, pert_id = pid, tau = tau, rank = rank,
      pct_of_database = pct, stringsAsFactors = FALSE)
    cat(sprintf("%-10s | %-12s | tau=%7.2f | rank=%4d/%d | %.2f%% 分位\n",
                comp, pid, tau, rank, nrow(df), pct))
  } else {
    cat(sprintf("%-10s | %-12s | 未在 tau 表中找到\n", comp, pid))
  }
}

if (length(rows) > 0) {
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out <- out[order(out$tau, decreasing = TRUE), ]
  write.csv(out, file.path(res_dir, "cmap_perilla_components_summary.csv"),
            row.names = FALSE)
  cat("\n已保存 cmap_perilla_components_summary.csv\n")
}
