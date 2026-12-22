# 合并 5 个在网络 + 18 个强制纳入，生成 23 靶基因完整模块映射总表
.libPaths(c("E:/R_libs", .libPaths()))

dir_out <- "E:/ich_rehab_sc/results"

targets <- c("Nfkb1","Trp53","Bax","Bcl2","Casp3","Casp8","Mapk1","Mapk8","Mapk14",
             "Pparg","Ptgs2","Sod1","Sod2","Cat","Gpx1","Nqo1","Hmox1","Hif1a",
             "Vegfa","Akt1","Mtor","Cdkn1a","Mmp9")

modules_df <- readRDS(file.path(dir_out, "hdwgcna_modules.rds"))
forced_df <- read.csv(file.path(dir_out, "hdwgcna_forced_targets.csv"), stringsAsFactors = FALSE)

# 5 个在网络的靶基因
targets_in_net <- intersect(targets, modules_df$gene_name)
targets_out_net <- setdiff(targets, modules_df$gene_name)
cat("在网络中:", length(targets_in_net), " 不在网络:", length(targets_out_net), "\n")

in_net_rows <- list()
for (g in targets_in_net) {
  mod_g <- modules_df$module[modules_df$gene_name == g]
  kme_col <- paste0("kME_", mod_g)
  kme_val <- if (kme_col %in% colnames(modules_df)) {
    modules_df[modules_df$gene_name == g, kme_col]
  } else NA_real_
  in_net_rows[[g]] <- data.frame(gene = g, module = mod_g, kME = kme_val,
                                 source = "in_network", stringsAsFactors = FALSE)
}
in_net_summary <- do.call(rbind, in_net_rows)

forced_summary <- data.frame(gene = forced_df$gene, module = forced_df$assigned_module,
                             kME = forced_df$pseudo_kme, source = "forced_assignment",
                             stringsAsFactors = FALSE)

full_map <- rbind(in_net_summary, forced_summary)
full_map <- full_map[order(full_map$gene), ]
write.csv(full_map, file.path(dir_out, "hdwgcna_target_module_full_map.csv"), row.names = FALSE)

cat("已写出 hdwgcna_target_module_full_map.csv\n")
cat("模块层证据覆盖:", length(unique(full_map$gene)), "靶基因 /", length(unique(full_map$module)), "模块\n")
cat("\n=== 23 靶基因模块归属总表 ===\n")
print(full_map)
