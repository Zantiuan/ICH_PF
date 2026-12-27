# -*- coding: utf-8 -*-
"""Update the Zenodo archive README from the V22 baseline to the V46 version.

Reads  upload_package/zenodo/README.md  (V22 baseline), upgrades it to the V46
deliverable version, and writes it back in place. The transformation is done by
explicit, anchored edits on the V22 text so the script is a deterministic
"update" and is idempotent (re-running after V46 is already in place is a no-op).

Changes covered:
  * header / DOI: V22 -> V46 (PF_ICH_v2, DOI 10.5281/zenodo.25534992), keep the
    V22 parent record (10.5281/zenodo.25534991) reference, and add a version
    comparison table (V22 -> V46).
  * content list: 01_manuscript V22 -> V46; 02_figures updated (GA + new Figure 2);
    05_objects slimmed to the V46 object set.
  * 05_objects section: replace with the V46 slimmed object table (3 files).
  * data notes: add a V46-rebuild note.
  * Zenodo metadata suggestion: describe the V46 archive contents.

Usage:
    python update_readme_v46.py
"""
import sys
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
README_PATH = BASE / "upload_package" / "zenodo" / "README.md"

# idempotency marker: once V46 content is written, re-running must do nothing.
V46_MARKER = "## 版本对照（V22 → V46）"

# ---------------------------------------------------------------------------
# 1. Header block: replace from the doc title up to the "dual-entry" heading.
# ---------------------------------------------------------------------------
HEADER_START = "# Zenodo 存档包（论文定版冻结）"
HEADER_END = "## 这个存档和 GitHub 怎么分工"

V46_HEADER = """# Zenodo 存档包（论文定版冻结 · V46）

配套论文：《Cell-type-, module- and regulon-resolved projection of compound target sets with effect-size tiering: a framework demonstrated with *Perilla frutescens* constituents in the recovering haemorrhagic mouse brain》（**V46**，定版版，DOI 已填入）。

**本存档（V46 / PF_ICH_v2）DOI：`10.5281/zenodo.25534992`**（稿件 Data availability 声明中的 DOI 即此地址，可直接引用）；其父记录（V22 冻结版）为 `10.5281/zenodo.25534991`。

## 版本对照（V22 → V46）

- 稿件版本：**V22（投稿版）→ V46（定版版）**，本存档为定版归档。
- 存档版本：**PF_ICH（V22 冻结版）→ PF_ICH_v2（V46 重建版）**，DOI 从 `10.5281/zenodo.25534991` 升为 `10.5281/zenodo.25534992`。
- 文件构成：V46 重建重写论文稿（V46）、更新图文摘要（Graphical Abstract）并新增 Figure 2（UMAP + 九类细胞组成）；`03_results`、`04_supplementary`、`05_objects`、`06_code` 保留并同步 V46 版本。
- 复现入口：Zenodo（V46 DOI）为定版单入口；分析代码持续更新于 GitHub `github.com/Zantiuan/ICH_PF`（release PF_ICH）。

"""

# ---------------------------------------------------------------------------
# 2. Content-list cells: 01_manuscript and 02_figures (V22 -> V46).
# ---------------------------------------------------------------------------
# Content-list cells: replace with unique substrings (avoids exact-line
# match fragility caused by line-leading newlines / full-width chars).
U_CELL01_A = "论文 V22（.docx，投稿版）+ Highlights_IJMS.docx"
U_CELL01_A_V46 = "论文 V46（.docx，定版版）+ Highlights_IJMS.docx"
U_CELL01_B = "投稿稿本体与编辑要求的 Highlights 单独文件"
U_CELL01_B_V46 = "定版稿本体与编辑要求的 Highlights 单独文件"
U_CELL02 = (
    "论文 Figure 1–10 及补充图（PNG；Figure 9 目标点时间动态为 PDF）；"
    "`graphical_abstract.png` 图文摘要"
)
U_CELL02_V46 = (
    "论文 Figure 1–10（含新增 **Figure 2**：UMAP + 九类细胞组成）及补充图"
    "（PNG；Figure 9 目标点时间动态为 PDF）；`graphical_abstract.png`（V46 版）图文摘要"
)

# ---------------------------------------------------------------------------
# 3. 05_objects section: slice from its heading to the next (03_results) heading.
# ---------------------------------------------------------------------------
SECTION_05_START = "## 05_objects：分析过程对象（瘦身归档）"
SECTION_05_END = "## 结果文件与稿件章节对应（03_results/）"

V46_SECTION_05 = """## 05_objects：分析过程对象（瘦身归档）

正文 Data availability 声明所列对象均在此目录，可逐项核对（V46 精简归档，较 V22 精简了分析中间对象）：


## V46 归档对象（3 项）：


## 文件 | 内容 | 规模
## `cell_metadata.rds` | 整合对象全部细胞元数据（144,724 核 × 10 列：样本、时间点、亚样本、重复、细胞型等） | 1.4 MB
## `umap_embedding.rds` | UMAP 嵌入（144,724 × 2） | 1.8 MB
## `hdwgcna_modules_kme.csv` | hdWGCNA 模块指派 + kME 表（2,000 基因 × 15 列：基因、模块、颜色、12 个 kME 列） | 0.5 MB

**原始 count 矩阵不在本存档内**：原始测序数据为公开数据集 CNP0006428（China National GeneBank），从 CNGB 获取；正文 Data availability 已写明，避免重复归档。

"""

# ---------------------------------------------------------------------------
# 4. Data notes: add a V46-rebuild note.
# ---------------------------------------------------------------------------
DATA_NOTES_OLD = (
    "- 全部分析代码见 `06_code/code_snapshot.zip`（与 GitHub 仓库同步："
    "https://github.com/Zantiuan/ICH_PF）。\n"
    "- 分析环境：R 4.3.3；依赖包清单见代码快照中 `01_environment/` 与 `README.md`。"
)
DATA_NOTES_NEW = (
    "- 全部分析代码见 `06_code/code_snapshot.zip`（与 GitHub 仓库同步："
    "https://github.com/Zantiuan/ICH_PF）。\n"
    "- 分析环境：R 4.3.3；依赖包清单见代码快照中 `01_environment/` 与 `README.md`。\n"
    "- 本存档为 V46 定版重建（PF_ICH_v2，DOI 见顶部），其代码快照与 GitHub release `PF_ICH` 保持一致。"
)

# ---------------------------------------------------------------------------
# 5. Zenodo metadata suggestion: describe the V46 archive contents.
# ---------------------------------------------------------------------------
META_DESC_OLD = (
    "This archive accompanies the methodological study on projecting compound target sets "
    "onto a single-nucleus atlas of the recovering haemorrhagic mouse brain (CNGB accession "
    "CNP0006428). It contains the processed analysis objects generated in the study — cell-level "
    "metadata and UMAP embedding, pseudobulk expression matrices, hdWGCNA module assignments and "
    "kME tables, SCENIC regulon lists and AUCell activity matrix, Slingshot lineage assignments, and "
    "all projection and statistical result tables — together with a snapshot of the analysis code "
    "(GitHub: https://github.com/Zantiuan/ICH_PF, release PF_ICH). Raw count matrices are not "
    "duplicated here because they are available from the CNGB record. The framework fixed three "
    "rules a priori (scores defined before analysis, inference at the level of independent "
    "biological units, significance read only within effect-size tiers) and reports one supported "
    "claim, one declined claim and one layer the data cannot evaluate."
)
META_DESC_NEW = (
    "This V46 archive (PF_ICH_v2) accompanies the methodological study on projecting compound "
    "target sets onto a single-nucleus atlas of the recovering haemorrhagic mouse brain (CNGB "
    "accession CNP0006428). It contains the processed analysis objects generated in the study — "
    "cell-level metadata and UMAP embedding, hdWGCNA module assignments and kME tables, SCENIC "
    "regulon lists and AUCell activity matrix, Slingshot lineage assignments, and all projection and "
    "statistical result tables — together with a snapshot of the analysis code (GitHub: "
    "https://github.com/Zantiuan/ICH_PF, release PF_ICH). Raw count matrices are not duplicated "
    "here because they are available from the CNGB record. The framework fixed three rules a "
    "priori (scores defined before analysis, inference at the level of independent biological "
    "units, significance read only within effect-size tiers) and reports one supported claim, one "
    "declined claim and one layer the data cannot evaluate."
)


def _read(path):
    return path.read_text(encoding="utf-8")


def _replace(text, old, new):
    if old not in text:
        raise SystemExit(
            "REPLACE NOT FOUND (old block not in README):\n%s" % old[:200]
        )
    return text.replace(old, new, 1)


def update():
    if not README_PATH.exists():
        raise SystemExit("README not found: %s" % README_PATH)
    text = _read(README_PATH)

    # idempotent guard
    if V46_MARKER in text:
        print("OK: README already at V46 (idempotent), skipping update.")
        return README_PATH

    # 1. header block (title -> dual-entry heading)
    end_hdr = text.index(HEADER_END)
    new_header = V46_HEADER  # keep trailing blank line so the next heading is separated
    text = text[: end_hdr] + new_header + text[end_hdr:]

    # 2. content-list cells (unique-substring replacements)
    text = _replace(text, U_CELL01_A, U_CELL01_A_V46)
    text = _replace(text, U_CELL01_B, U_CELL01_B_V46)
    text = _replace(text, U_CELL02, U_CELL02_V46)

    # 3. 05_objects section (slice by headings)
    s = text.index(SECTION_05_START)
    e = text.index(SECTION_05_END)
    text = text[:s] + V46_SECTION_05 + text[e:]

    # 4. data notes
    text = _replace(text, DATA_NOTES_OLD, DATA_NOTES_NEW)

    # 5. metadata description
    text = _replace(text, META_DESC_OLD, META_DESC_NEW)

    README_PATH.write_text(text, encoding="utf-8")
    print("OK: README updated V22 -> V46 at %s" % README_PATH)
    return README_PATH


if __name__ == "__main__":
    update()
