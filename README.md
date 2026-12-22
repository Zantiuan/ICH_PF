# Projection of compound target sets onto an ICH recovery snRNA-seq atlas — analysis code

本仓库为论文**分析代码**，配套稿件：《Cell-type-, module- and regulon-resolved projection of compound target sets with effect-size tiering: a framework demonstrated with Perilla frutescens constituents in the recovering hemorrhagic mouse brain》（当前版本 V22，见 Zenodo 存档，DOI: 10.5281/zenodo.25534991）。

## 数据来源（均为公开数据，无需随仓库分发）

- **CNP0006428**：公开单核转录组数据集（China National GeneBank），胶原酶诱导小鼠脑出血恢复期模型，72 样本（24 生物学单位 × 3 技术重复）、144,724 核。按 CNGB 数据使用协议下载后放入 `data/`。
- **Connectivity Map（clue.io）**：公开数据库，脚本通过其 API 提交双向签名查询作业。
- 23 个紫苏成分靶基因清单与各步骤参数见脚本头部注释。

## 目录结构

```
analysis/          核心分析 R 脚本（按编号顺序运行）
env/               R 环境与依赖包安装脚本（首次复现用）
doc_generation/    论文 docx 版本演进的 Python 生成脚本（20–36）
archive/           从分析对象导出 Zenodo 瘦身归档对象的脚本
```

## 分析流程与脚本对应

| 步骤 | 脚本 |
| --- | --- |
| 样本合并与 QC | `03_merge_qc.R`、`03b_final_merge.R` |
| Seurat 对象与表达矩阵 | `03c_create_seurat.R`、`04_pass1_gene_expr.R` |
| Harmony 整合、聚类与九类细胞注释 | `05_integrate_cluster_annotate.R`、`05b_annotate_celltypes.R` |
| hdWGCNA 共表达模块（11 模块 / 2,000 基因） | `06_hdwgcna_modules.R` |
| SCENIC 调控网络（72 regulon） | `07_scenic_tf_network.R`、`07b_scenic_postprocess.R` |
| Slingshot 拟时序（10 lineage） | `08_slingshot_trajectory.R`、`11_slingshot_figures.R` |
| regulon 活性热图 | `09_regulon_heatmap_all.R` |
| 靶点细胞型分布图 | `10_target_distribution_plots.R`、`10a_extract_target_expr.R` |
| 靶点时间动态图 | `10_timepoint_dynamics_png.R`、`10_timepoint_target_dynamics.R` |
| 靶点–模块原生 kME 映射 | `12_hdwgcna_force_targets.R`、`12b_merge_module_map.R` |
| 置换检验（细胞型特异性） | `13_permutation_test.R` |
| pseudobulk limma-voom 配对检验（72→24 单位取均值） | `15_pseudobulk_limma.R`、`15b_pseudobulk_avg_techrep.R` |
| 层间一致性置换检验（B = 10,000） | `16_layer_consistency_perm.R`、`16b_build_universes.R`、`16c_layer_consistency_random_sets.R` |
| 时间混合模型（nlme）与动物间方差 | `16_temporal_mixed_models.R`、`16d_per_mouse_between_animal_SD.R` |
| 伪时间 × 损伤天数 Spearman | `17_pseudotime_spearman.R` |
| CMap 反向匹配与双向签名重做 | `17_cmap_reverse_match.R`、`18_cmap_bidirectional.R`、`18_parse_cmap_results.R`、`19_cmap_perilla_match.R` |
| 兴奋性/抑制性神经元标记小提琴图（补充） | `18b_neuron_subtype_violin.R` |

## 环境要求

- R 4.3.3（Windows / Positron）；Python 3（仅 `doc_generation/` 需要，依赖 `python-docx`）
- R 包：Seurat、SeuratObject、SummarizedExperiment、hdWGCNA、SCENIC、RcisTarget、slingshot、ComplexHeatmap、circlize、cubature、dplyr、ggplot2、harmony、httr、irlba、jsonlite、limma、nlme、patchwork、pheatmap、tidyr、tidyverse、Matrix
- 安装：在 R 中按序运行 `env/` 下脚本（`01_install_r_core.R` → `02m_install_slingshot_bin_verify_hdwgcna.R`）

## 复现步骤

1. 从 CNGB 获取 CNP0006428 表达矩阵与样本元数据，放入 `data/`；
2. 按 `analysis/` 中编号顺序运行（03 → 19）；
3. 数值结果输出至 `results/`，图输出至 `figures/`；
4. 论文各版本 docx 由 `doc_generation/` 脚本基于前一版本生成（V5 → V22）；
5. （可选）运行 `archive/export_zenodo_objects.R`，从整合对象导出 Zenodo 存档所需的瘦身对象（元数据、UMAP、pseudobulk、kME、AUCell、谱系指派表）。

## 引用

数据：CNP0006428（China National GeneBank）；方法与结果请引用上述论文。
