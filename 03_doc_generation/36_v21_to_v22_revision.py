# -*- coding: utf-8 -*-
"""
V21 -> V22 修订脚本（《紫苏脑出血snRNA-seq三重映射论文》投稿前终审 A/B 级落实）

改动清单：
1. 引言 ②③ 对调：consequences 段（"The consequences of these conventions are measurable..."）
   移至紫苏段之前，紫苏段回到第 3 位，使 "these conventions" 与 ① 直连。
2. 紫苏段内："This class of input is deliberately the hardest case..." 句从
   "Comprehensive reviews..." 与 "However, these studies predominantly report..." 之间
   移到该段末尾（紧随 "However, these studies predominantly report..." 句）。
3. Data availability 整段替换为终审文档备好的英文（真实 DOI、GitHub 仓库 URL + 许可、
   瘦身对象清单、原始 count 说明；去掉句首 "Data availability: " 前缀，与章节标题不重复）。
4. 关键词：补 "Keywords: " 前缀；"pseudotime trajectory" -> "effect-size tiering"。
5. 讨论第 2 段末句 "the four claims refused here" 改口径，与三分法一致。
6. Table S2 的 Casp8 误标：经逐行复核（V19/V20/V21 文档、Zenodo CSV、E 盘原始 CSV
   共 24 行 Casp3/Casp8 行），基因列与数值全部正确，无需改动（记录复核结论）。

另按投稿执行清单生成 Highlights 单独文件 Highlights_IJMS.docx。

用法：python 36_v21_to_v22_revision.py
"""
import shutil
from docx import Document

SRC = "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V21.docx"
DST = "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V22.docx"
HL  = "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/Highlights_IJMS.docx"

shutil.copy(SRC, DST)
doc = Document(DST)


# ---------------- 辅助函数 ----------------
def set_para(p, new_text):
    """整段替换：保留首 run 的格式，其余 run 清空。"""
    runs = p.runs
    if not runs:
        p.add_run(new_text)
        return
    runs[0].text = new_text
    for r in runs[1:]:
        r.text = ""


def replace_span(p, old, new):
    """跨 run 安全替换：同段内将 old 替换为 new（每次替换首个匹配）。
    注意：covered 中记录的是 old 在每个 run 内的局部偏移，不是 run 在全文中的起始位置。"""
    if old not in p.text:
        return
    full = "".join(r.text for r in p.runs)
    idx = full.find(old)
    pos = 0
    covered = []  # (run, old 在 run 内的起始偏移, old 在 run 内的结束偏移)
    for r in p.runs:
        rlen = len(r.text)
        if idx < pos + rlen and idx + len(old) > pos:
            s = max(idx - pos, 0)
            e = min(idx + len(old) - pos, rlen)
            covered.append((r, s, e))
        pos += rlen
    if not covered:
        return
    if len(covered) == 1:
        r, s, e = covered[0]
        r.text = r.text[:s] + new + r.text[e:]
    else:
        # 首 run：保留前缀后接新文；中间 run 清空；末 run：仅保留 old 之后的后缀
        first_r, s0, _ = covered[0]
        first_r.text = first_r.text[:s0] + new
        for r, s, e in covered[1:-1]:
            r.text = ""
        last_r, _, eL = covered[-1]
        last_r.text = last_r.text[eL:]


# ---------------- 抓取段落对象引用（在任何结构性移动之前） ----------------
p_kw      = doc.paragraphs[9]      # 关键词段
p_da      = doc.paragraphs[110]    # Data availability 内容段
p_disc2   = doc.paragraphs[96]     # 讨论第 2 段
p_intro1  = doc.paragraphs[17]     # ① 通病
p_perilla = doc.paragraphs[18]     # ② 紫苏（待对调到第 3 位）
p_conseq  = doc.paragraphs[19]     # ③ consequences（待对调到第 2 位）

# ---------------- 4. 关键词 ----------------
KW_NEW = ("Keywords: intracerebral hemorrhage; recovery phase; single-nucleus RNA "
          "sequencing; target-set projection; Perilla frutescens; hdWGCNA; SCENIC; "
          "effect-size tiering")
assert "pseudotime trajectory" in p_kw.text, "关键词段与预期不符"
set_para(p_kw, KW_NEW)
print("[4] 关键词已更新")

# ---------------- 3. Data availability ----------------
DA_NEW = (
    "The snRNA-seq dataset analysed in this study is publicly available in the China "
    "National GeneBank (CNGB) under accession CNP0006428. Processed data and analysis "
    "code generated in this study are archived at Zenodo (DOI: 10.5281/zenodo.25534991), "
    "which snapshots the GitHub repository https://github.com/Zantiuan/ICH_PF (release "
    "PF_ICH, CC-BY-4.0). The archive contains the cell-level metadata and UMAP embedding, "
    "pseudobulk expression matrices, the hdWGCNA module assignments and kME tables, the "
    "SCENIC regulon lists and AUCell activity matrix, the Slingshot lineage assignments, "
    "and all projection and statistical result tables reported here. Raw count matrices "
    "are not duplicated in the archive because they are available from the CNGB record; "
    "analysis was performed with publicly available packages (Seurat, Harmony, hdWGCNA, "
    "SCENIC, Slingshot, WGCNA), cited in the References."
)
assert "10.5281/zenodo.25534991" in p_da.text, "Data availability 段与预期不符"
set_para(p_da, DA_NEW)
print("[3] Data availability 已整段替换")

# ---------------- 5. 讨论第 2 段末句改口径 ----------------
OLD_CLAIM = ("Each of the four claims refused here is precisely the claim the "
             "conventional pipeline would have produced from the same data.")
NEW_CLAIM = ("Each of the four claims set aside here — one declined, one not evaluable, "
             "two graded below the strong tier — is precisely the claim the conventional "
             "pipeline would have produced from the same data.")
assert OLD_CLAIM in p_disc2.text, "讨论末句与预期不符"
_expected = p_disc2.text.replace(OLD_CLAIM, NEW_CLAIM, 1)
replace_span(p_disc2, OLD_CLAIM, NEW_CLAIM)
# 逐字比对：替换后的段落必须与预期文本完全一致
assert p_disc2.text == _expected, "讨论段替换结果与预期不符"
print("[5] 讨论末句 four claims refused 已改口径（逐字比对通过）")

# ---------------- 2. 紫苏段内 hardest case 句后移 ----------------
HARD = ("This class of input is deliberately the hardest case for the framework: plant "
        "secondary-metabolite target sets are the most common and the most "
        "homogeneity-prone input in network pharmacology — few targets, heavily "
        "overlapping congener profiles, and frequent inclusion of components that should "
        "not be recommended — so exercising the rules on the most unfavourable input "
        "exposes their boundaries more sharply than a clean drug-target set would.")
assert HARD in p_perilla.text, "hardest case 句未找到"
# 从原位置移除（句后跟一个空格），再追加到段末
body = p_perilla.text.replace(HARD + " ", "", 1)
assert HARD not in body, "hardest case 句移除失败"
new_body = body + " " + HARD
set_para(p_perilla, new_body)
# 校验：该句现在位于段末
tail = p_perilla.text[-len(HARD):]
assert tail == HARD, "hardest case 句未落在段末"
print("[2] hardest case 句已移到紫苏段末尾")

# ---------------- 1. 引言 ②③ 对调（lxml 元素移动，最后执行） ----------------
# 目标顺序：① p_intro1 -> ③ p_conseq -> ② p_perilla -> (We re-analyzed 段)
p_perilla._p.addprevious(p_conseq._p)
print("[1] 引言 ②③ 对调完成（consequences 段已前移）")

doc.save(DST)
print("已保存:", DST)

# ---------------- 验证 ----------------
doc2 = Document(DST)
paras = doc2.paragraphs
full = "\n".join(p.text for p in paras)

print("\n===== 验证 =====")
ok = True

# 1) 引言顺序：consequences 在紫苏之前，且均在 "We re-analyzed" 之前
idx_intro1 = next(i for i, p in enumerate(paras) if p.text.startswith("Mapping compound target lists"))
idx_conseq = next(i for i, p in enumerate(paras) if p.text.startswith("The consequences of these conventions"))
idx_perilla = next(i for i, p in enumerate(paras) if p.text.startswith("The five compounds used here"))
idx_we = next(i for i, p in enumerate(paras) if p.text.startswith("We re-analyzed the CNP0006428"))
assert idx_intro1 < idx_conseq < idx_perilla < idx_we, "引言顺序不对"
print(f"[1] 引言顺序正确：[{idx_intro1}]① < [{idx_conseq}]③ < [{idx_perilla}]② < [{idx_we}]We re-analyzed")

# 2) hardest case 句在紫苏段末
p_per = paras[idx_perilla]
assert p_per.text.endswith(HARD), "hardest case 句不在段末"
# 且句中不再出现在 "However" 之前
assert p_per.text.index("However, these studies") < p_per.text.index(HARD), "hardest case 句位置不对"
print("[2] hardest case 句位于紫苏段末尾，文献脉络已连通")

# 3) Data availability
assert "10.5281/zenodo.25534991" in full
assert "https://github.com/Zantiuan/ICH_PF" in full
assert "CC-BY-4.0" in full
assert "Raw count matrices are not duplicated" in full
assert "XXXXXXXXXX" not in full
print("[3] Data availability 含 DOI、GitHub URL、许可、瘦身对象清单与原始 count 说明")

# 4) 关键词
kw_p = paras[9]
assert kw_p.text == KW_NEW, "关键词段不符"
assert "pseudotime trajectory" not in full, "pseudotime trajectory 残留"
print("[4] 关键词前缀与换词完成")

# 5) 讨论口径
assert "four claims refused" not in full, "four claims refused 残留"
assert "four claims set aside here — one declined, one not evaluable, two graded below the strong tier" in full
print("[5] 讨论末句口径与三分法一致")

# 结构完整性
assert len(doc2.tables) == 5, "表格数异常"
assert "Casp8" in doc2.tables[4].rows[60].cells[0].text  # Table S2 Casp8 块仍在（合法）
print("结构完整：段落", len(paras), "段，表格 5 张")

# ---------------- Highlights 单独成文件 ----------------
hl_doc = Document()
h = hl_doc.add_heading("Highlights", level=1)
items = [
    "(1) Three a priori rules for projecting compound target sets onto atlases.",
    "(2) 22 of 23 targets enriched; 3 strong, 8 moderate, 11 weak, 1 not enriched.",
    "(3) Pseudotime is uncorrelated with injury day (rho = 0.001, 10 lineages).",
    "(4) The module layer is underpowered at four links and is not evaluated.",
    "(5) Perilla constituents serve as a test set; no therapeutic claim is made.",
]
for it in items:
    hl_doc.add_paragraph(it)
hl_doc.save(HL)
print("已生成:", HL)

print("\n全部验证通过。")
