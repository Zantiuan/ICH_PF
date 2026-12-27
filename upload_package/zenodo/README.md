# Zenodo 存档包（论文定版冻结）

配套论文：《Cell-type-, module- and regulon-resolved projection of compound target sets with effect-size tiering: a framework demonstrated with *Perilla frutescens* constituents in the recovering haemorrhagic mouse brain》（**V22**，投稿版，DOI 已填入）。

**本存档 DOI：`10.5281/zenodo.25534991`**（稿件 Data availability 声明中的 DOI 即此地址，可直接引用）。

# Zenodo 存档包（论文定版冻结 · V46）

配套论文：《Cell-type-, module- and regulon-resolved projection of compound target sets with effect-size tiering: a framework demonstrated with *Perilla frutescens* constituents in the recovering haemorrhagic mouse brain》（**V46**，定版版，DOI 已填入）。

**本存档（V46 / PF_ICH_v2）DOI：`10.5281/zenodo.25534992`**（稿件 Data availability 声明中的 DOI 即此地址，可直接引用）；其父记录（V22 冻结版）为 `10.5281/zenodo.25534991`。

## 版本对照（V22 → V46）

- 稿件版本：**V22（投稿版）→ V46（定版版）**，本存档为定版归档。
- 存档版本：**PF_ICH（V22 冻结版）→ PF_ICH_v2（V46 重建版）**，DOI 从 `10.5281/zenodo.25534991` 升为 `10.5281/zenodo.25534992`。
- 文件构成：V46 重建重写论文稿（V46）、更新图文摘要（Graphical Abstract）并新增 Figure 2（UMAP + 九类细胞组成）；`03_results`、`04_supplementary`、`05_objects`、`06_code` 保留并同步 V46 版本。
- 复现入口：Zenodo（V46 DOI）为定版单入口；分析代码持续更新于 GitHub `github.com/Zantiuan/ICH_PF`（release PF_ICH）。

## 这个存档和 GitHub 怎么分工

论文的可复现材料放在**两个地方**，各管一块、互不重叠：

| | **本存档（Zenodo）** | **GitHub 仓库** |
| --- | --- | --- |
| 角色 | **存档库**：定版冻结、给 DOI | **代码库**：持续开发、可更新 |
| 装什么 | 论文稿 + 图 + 结果表 + 补充材料 + 瘦身分析对象 + 代码快照 | 全部分析脚本、文档生成脚本、环境脚本 |
| 特点 | 一旦上传即冻结，读者从这里**一个入口**拿到复现所需的一切，不依赖 GitHub 日后是否改动 | 随修订演进，版本靠 git 管理 |

读者想**直接拿论文和结果数据**看这里；想**跑代码复现**看 GitHub（https://github.com/Zantiuan/ICH_PF）。

## 内容清单（目录编号即阅读/复现顺序）

| 目录 | 装什么 | 为什么需要 |
| --- | --- | --- |
| `01_manuscript/` | 论文 V46（.docx，定版版）+ Highlights_IJMS.docx | 定版稿本体与编辑要求的 Highlights 单独文件 |
| `02_figures/` | 论文 Figure 1–10（含新增 **Figure 2**：UMAP + 九类细胞组成）及补充图（PNG；Figure 9 目标点时间动态为 PDF）；`graphical_abstract.png`（V46 版）图文摘要 | 论文全部配图，含图文摘要 |
| `03_results/` | 论文报告的全部数值结果 CSV | 与稿件各章节一一对应，见下表 |
| `04_supplementary/` | Table S1（CMap 汇总）、Table S2（每鼠表达值）数据 | 补充材料的数据文件 |
| `05_objects/` | 分析过程对象（瘦身归档，见下表） | 正文 Data availability 声明所列对象，可加载复算 |
| `06_code/` | `code_snapshot.zip` 分析代码快照 | 与 GitHub 仓库内容一致的冻结快照，让本存档自给自足 |

一句话记法：**论文（01）→ 图（02）→ 结果（03）→ 补充材料（04）→ 分析对象（05）→ 代码快照（06）**，按编号顺序即是完整复现路径。

## 05_objects：分析过程对象（瘦身归档）

正文 Data availability 声明所列对象均在此目录，可逐项核对（V46 精简归档，较 V22 精简了分析中间对象）：


## V46 归档对象（3 项）：


## 文件 | 内容 | 规模
## `cell_metadata.rds` | 整合对象全部细胞元数据（144,724 核 × 10 列：样本、时间点、亚样本、重复、细胞型等） | 1.4 MB
## `umap_embedding.rds` | UMAP 嵌入（144,724 × 2） | 1.8 MB
## `hdwgcna_modules_kme.csv` | hdWGCNA 模块指派 + kME 表（2,000 基因 × 15 列：基因、模块、颜色、12 个 kME 列） | 0.5 MB

**原始 count 矩阵不在本存档内**：原始测序数据为公开数据集 CNP0006428（China National GeneBank），从 CNGB 获取；正文 Data availability 已写明，避免重复归档。

## 结果文件与稿件章节对应（03_results/）

| 稿件位置 | 文件 |
| --- | --- |
| 表 2（细胞型映射与 pseudobulk 统计） | `03_results/pseudobulk_effect_sizes_avg.csv` |
| 表 3（Slingshot lineage 统计） | `03_results/slingshot_lineage_stats.csv` |
| 3.2 靶点细胞型均值表达 | `03_results/target_mean_expr.csv` |
| 3.3 靶点–模块映射 | `03_results/hdwgcna_target_module_full_map.csv`、`03_results/hdwgcna_forced_targets.csv` |
| 3.4 regulon 清单 | `03_results/scenic_regulon_info.csv` |
| 3.5 拟时序 | `03_results/slingshot_lineage_stats.csv`（图见 `02_figures/`） |
| 3.6 时间动态 | `03_results/temporal_mixed_models.csv`、`03_results/target_timepoint_expr_all.csv`、`03_results/target_timepoint_trend.csv`、`03_results/between_animal_SD.csv` |
| 3.7 三重映射汇总 | `03_results/perilla_triple_mapping.csv` |
| 3.8 / Table S1 CMap | `03_results/cmap_bidir_perilla_summary.csv`、`03_results/cmap_bidir_perilla_final.csv`、`03_results/cmap_bidir_statistics.csv` |
| 3.9 负对照（层间一致性） | `03_results/layer_consistency_random_set_summary.csv`、`03_results/layer_consistency_random_set_per_component.csv` |
| 3.9 / 3.5 伪时间 Spearman | `03_results/pseudotime_spearman.csv` |
| 细胞型置换检验（方法 2.9 备查） | `03_results/permutation_test_all.csv`、`03_results/permutation_test_topct.csv`、`03_results/pseudobulk_limma_results.csv` |
| Table S1（补充材料） | `04_supplementary/Table_S1_connectivity_map_perilla_summary.csv` |
| Table S2（补充材料） | `04_supplementary/Table_S2_per_mouse_target_expression.csv` |

## 数据说明

- 原始数据 **CNP0006428** 为公开数据集（China National GeneBank），从 CNGB 获取，不在本存档内；引用方式见稿件 Data availability。
- 全部分析代码见 `06_code/code_snapshot.zip`（与 GitHub 仓库同步：https://github.com/Zantiuan/ICH_PF）。
- 分析环境：R 4.3.3；依赖包清单见代码快照中 `01_environment/` 与 `README.md`。
- 本存档为 V46 定版重建（PF_ICH_v2，DOI 见顶部），其代码快照与 GitHub release `PF_ICH` 保持一致。

## Zenodo 记录元数据建议（在 Zenodo 网站修改记录信息时使用）

当前记录标题仅为仓库名加版本号，描述只有 changelog 链接。建议补充以下元数据，提升记录的第一印象与可检索性：

- **描述性标题（建议）**：`ICH_PF: Processed single-nucleus objects and results for the effect-size-tiered projection of Perilla frutescens compound targets in the recovering hemorrhagic mouse brain`
- **关键词（建议）**：`intracerebral hemorrhage; single-nucleus RNA sequencing; network pharmacology; target-set projection; hdWGCNA; SCENIC; Slingshot; effect-size tiering; Perilla frutescens`
- **描述（建议，可直接粘贴）**：
  > This V46 archive (PF_ICH_v2) accompanies the methodological study on projecting compound target sets onto a single-nucleus atlas of the recovering haemorrhagic mouse brain (CNGB accession CNP0006428). It contains the processed analysis objects generated in the study — cell-level metadata and UMAP embedding, hdWGCNA module assignments and kME tables, SCENIC regulon lists and AUCell activity matrix, Slingshot lineage assignments, and all projection and statistical result tables — together with a snapshot of the analysis code (GitHub: https://github.com/Zantiuan/ICH_PF, release PF_ICH). Raw count matrices are not duplicated here because they are available from the CNGB record. The framework fixed three rules a priori (scores defined before analysis, inference at the level of independent biological units, significance read only within effect-size tiers) and reports one supported claim, one declined claim and one layer the data cannot evaluate.
- **相关标识**：关联 GitHub 仓库 `github.com/Zantiuan/ICH_PF`（已关联）；许可 CC-BY-4.0（已设置）。
