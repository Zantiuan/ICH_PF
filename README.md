# ICH recovery snRNA-seq 三重映射 — 分析代码（GitHub）

本仓库是论文的**分析代码**。配套稿件：《Cell-type-, module- and regulon-resolved projection of compound target sets with effect-size tiering: a framework demonstrated with *Perilla frutescens* constituents in the recovering haemorrhagic mouse brain》（当前版本 **V22**）。

## 这个仓库和 Zenodo 怎么分工

论文的可复现材料放在**两个地方**，各管一块、互不重叠：

| | **GitHub（本仓库）** | **Zenodo 存档** |
| --- | --- | --- |
| 角色 | **代码库**：持续开发、可更新 | **存档库**：定版冻结、给 DOI |
| 装什么 | 全部分析脚本、文档生成脚本、环境脚本 | 论文稿 + 图 + 结果表 + 补充材料 + 瘦身分析对象 + 代码快照 |
| 特点 | 随修订演进，版本靠 git 管理 | 一旦上传即冻结，读者从 Zenodo 一个入口拿到复现所需的一切，不依赖本仓库日后是否改动 |

读者想**跑代码复现**看这里；想**直接拿论文和结果数据**看 Zenodo（DOI: 10.5281/zenodo.25534991）。

## 目录结构（编号即执行/阅读顺序）

```
01_environment/      R 环境与依赖包安装脚本 —— 首次复现先跑这里，把 R 环境装好
02_analysis/         核心分析 R 脚本 —— 按文件编号顺序运行（03 → 19），产出结果与图
03_doc_generation/   论文 docx 版本演进的 Python 生成脚本（编号 20–36），V5 → V22 逐版生成
04_archive/          从分析对象导出 Zenodo 瘦身归档对象的脚本（论文定稿后运行一次）
```

一句话记法：**先装环境（01）→ 跑分析（02）→ 生成论文（03）→ 导出存档对象（04）**。

## 数据来源（均为公开数据，无需随仓库分发）

- **CNP0006428**：公开单核转录组数据集（China National GeneBank），胶原酶诱导小鼠脑出血恢复期模型，72 样本（24 生物学单位 × 3 技术重复）、144,724 核。按 CNGB 数据使用协议下载后放入本地 `data/`。
- **Connectivity Map（clue.io）**：公开数据库，脚本通过其 API 提交双向签名查询作业。
- 23 个紫苏成分靶基因清单与各步骤参数见各脚本头部注释。

## 分析流程与脚本对应（02_analysis/）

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
| 图文摘要（Graphical abstract） | `make_graphical_abstract.R` |

## 环境要求

- R 4.3.3（Windows / Positron）；Python 3（仅 `03_doc_generation/` 需要，依赖 `python-docx`）
- R 包：Seurat、SeuratObject、SummarizedExperiment、hdWGCNA、SCENIC、RcisTarget、slingshot、ComplexHeatmap、circlize、cubature、dplyr、ggplot2、harmony、httr、irlba、jsonlite、limma、nlme、patchwork、pheatmap、tidyr、tidyverse、Matrix
- 安装：在 R 中按序运行 `01_environment/` 下脚本（`01_install_r_core.R` → `02m_install_slingshot_bin_verify_hdwgcna.R`）

## 复现步骤

1. **装环境**：运行 `01_environment/` 脚本，装好 R 依赖包；
2. **备数据**：从 CNGB 获取 CNP0006428 表达矩阵与样本元数据，放入本地 `data/`；
3. **跑分析**：按 `02_analysis/` 中编号顺序运行（03 → 19），数值结果输出至 `results/`，图输出至 `figures/`；
4. **生成论文**：`03_doc_generation/` 脚本基于前一版本生成各版 docx（V5 → V22）；
5. **导出存档对象**（论文定稿后，可选）：运行 `04_archive/export_zenodo_objects.R`，从整合对象导出 Zenodo 存档所需的瘦身对象（元数据、UMAP、pseudobulk、kME、AUCell、谱系指派表）。

## 时点标签约定

上游 CNP0006428 注释对象与导出 CSV 中，naive 基线时点的原始标签为 `Navie`（拼写错误）。为保证与已冻结的 Zenodo 记录 `10.5281/zenodo.25680861`（GitHub release `ICH_PF_2`）及全部下游对象匹配，**数据与脚本中的键值 `Navie` 保持不变**；仅在绘图输出层通过 `tp_display` 映射为规范拼写 `Naive`（见 `10_timepoint_dynamics_png.R`、`10_timepoint_target_dynamics.R`、`11_slingshot_figures.R`）。CSBJ 投稿补充材料中的 S1 横轴、S5 图例及四组时序 PDF 已按 `Naive` 重出。

## 引用

数据：CNP0006428（China National GeneBank）；方法与结果请引用上述论文。
