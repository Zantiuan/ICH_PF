# -*- coding: utf-8 -*-
"""V19 -> V20: 按《紫苏ICH论文_V19审稿意见_20261222.docx》修订
A级：三分法（支持/拒绝/不可评估）——模块层改"不可评估"（摘要+3.9+讨论+结论+3.7）
B级：Casp3 句对齐、引言段落换序并删重复设问、3.6 末句
C级：211 词摘要、五条 ≤85 字符 Highlights、Table 4 撤除（表体移入补充表 S1）、
     拼写统一美式（正文）、Table S2 的 Navie→Naive
占位符（Zenodo/Funding/CRediT）保留，待用户提供。
"""
from docx import Document

SRC = r'紫苏脑出血snRNA-seq三重映射论文_V19.docx'
DST = r'紫苏脑出血snRNA-seq三重映射论文_V20.docx'

doc = Document(SRC)


def replace_span(p, old, new):
    runs = list(p.runs)
    full = "".join(r.text for r in runs)
    idx = full.find(old)
    if idx < 0:
        raise RuntimeError("NOT FOUND: " + old[:60])
    end = idx + len(old)
    pos = 0
    ov = []
    for r in runs:
        r_start, r_end = pos, pos + len(r.text)
        pos = r_end
        if r_end > idx and r_start < end:
            ov.append((r, r_start, r_end))
    if not ov:
        raise RuntimeError("span replace failed: " + old[:60])
    if len(ov) == 1:
        r, rs, _ = ov[0]
        r.text = r.text[: idx - rs] + new + r.text[end - rs:]
        return
    for i, (r, rs, _) in enumerate(ov):
        if i == 0:
            r.text = r.text[: idx - rs]
        elif i == len(ov) - 1:
            r.text = new + r.text[end - rs:]
        else:
            r.text = ""


def set_para(idx, text):
    p = doc.paragraphs[idx]
    if p.runs:
        p.runs[0].text = text
        for r in p.runs[1:]:
            r.text = ""
    else:
        p.add_run(text)


def global_replace(p, pairs):
    for old, new in pairs:
        # 循环替换：replace_span 每次只替换首个匹配，同段多处出现需循环至全部消除
        while old in "".join(r.text for r in p.runs):
            replace_span(p, old, new)


# ========== C级：摘要（211 词，三分法口径，审稿意见文档成品） ==========
ABSTRACT_211 = (
"Background: Compound target lists are routinely projected onto single-cell atlases, but the "
"prevailing practice — ranking by mean expression, forcing genes outside the network into modules, "
"and testing enrichment across pooled cells — yields convergence that cannot be falsified. Methods: We "
"fixed three rules a priori: every score defined before analysis; inference across the 24 independent "
"biological units of the atlas rather than across pooled nuclei; and interpretation of significance only "
"within effect-size tiers (fold ≥ 1.5 strong, 1.2–1.5 moderate, < 1.2 weak). The framework was applied to "
"a public single-nucleus atlas of mouse intracerebral hemorrhage (72 samples, 144,724 nuclei, nine cell "
"types, 11 modules, 72 regulons), using 23 target genes of five Perilla frutescens constituents as a test "
"set. Results: Twenty-two of 23 targets were cell-type enriched, but only 3 strongly, 8 moderately and 11 "
"weakly. One conventional claim failed its control: pseudotime was uncorrelated with injury day (rho = 0.001). "
"The module layer could not be evaluated, because only four target–module links entered its test (P = 0.659). "
"Nine targets differed between the acute and recovery phases. Conclusions: The main output of a projection is "
"the convergence it declines to report; explicit scores, unit-level inference and effect-size tiering convert "
"an association list into graded, falsifiable claims that transfer to any annotated atlas."
)
set_para(8, ABSTRACT_211)

# ========== C级：Highlights（五条 ≤85 字符，审稿意见文档成品） ==========
set_para(11, "(1) Three a priori rules for projecting compound target sets onto atlases.")
set_para(12, "(2) 22 of 23 targets enriched; 3 strong, 8 moderate, 11 weak, 1 not enriched.")
set_para(13, "(3) Pseudotime is uncorrelated with injury day (rho = 0.001, 10 lineages).")
set_para(14, "(4) The module layer is underpowered at four links and is not evaluated.")
set_para(15, "(5) Perilla constituents serve as a test set; no therapeutic claim is made.")

# ========== B级：引言段落换序（紫苏段前移，[18] 与 [19] 互换） ==========
t_consequences = doc.paragraphs[18].text   # consequences + Here we ask + rules + test set
t_perilla = doc.paragraphs[19].text        # 紫苏药理段
set_para(18, t_perilla)
set_para(19, t_consequences)

# 引言第 4 段：删掉重复设问句，只留具体做法
replace_span(doc.paragraphs[20],
"To answer that question, we re-analyzed",
"We re-analyzed")

# 紫苏段（现位于第 2 段）前置"为何用最不利输入"的理由一句（审稿意见第七节建议）
replace_span(doc.paragraphs[18],
"Comprehensive reviews further document the neuroprotective, anti-inflammatory and antioxidant potential of Perilla frutescens and its constituents[12,37]. However, these studies predominantly report bulk-tissue, cell-line or pathway-level readouts;",
"Comprehensive reviews further document the neuroprotective, anti-inflammatory and antioxidant potential of Perilla frutescens and its constituents[12,37]. This class of input is deliberately the hardest case for the framework: plant secondary-metabolite target sets are the most common and the most homogeneity-prone input in network pharmacology — few targets, heavily overlapping congener profiles, and frequent inclusion of components that should not be recommended — so exercising the rules on the most unfavourable input exposes their boundaries more sharply than a clean drug-target set would. However, these studies predominantly report bulk-tissue, cell-line or pathway-level readouts;")

# ========== B级：Casp3 句对齐（3.2） ==========
replace_span(doc.paragraphs[57],
"whereas Casp3 was expressed at comparable, low levels across all nine cell types (a descriptive microglial peak not accompanied by a measurable enrichment difference; see below).",
"whereas Casp3 was expressed at comparable, low levels across all nine cell types, its statistically significant pseudobulk enrichment resting on an enrichment fold of 1.04, at the lower bound of the weak tier (Table 2).")

# ========== B级：3.6 末句 ==========
replace_span(doc.paragraphs[83],
"— confirming the acute-phase elevation and progressive resolution of these signaling genes.",
"— consistent with the acute-phase elevation and progressive resolution of these signaling genes.")
replace_span(doc.paragraphs[83],
"This pattern is consistent with a shift from acute inflammatory and hypoxic signaling toward antioxidant and repair programs during recovery, and it aligns with the reported resolution of neuroinflammation and onset of myelin repair in this atlas[3].",
"This pattern is consistent with, but is not evidence for, a shift from acute inflammatory and hypoxic signaling toward antioxidant and repair programs during recovery, and it aligns with the reported resolution of neuroinflammation and onset of myelin repair in this atlas[3].")

# ========== A级：3.7 三分法口径 ==========
set_para(87,
"Combining the three layers, the projection produced 89 association instances linking the five test-set "
"constituents to specific cell types, modules and regulons, which reduce to 23 convergence nodes (Figure 10; "
"Table 2). Luteolin and perilla aldehyde shared the neuronal MAPK targets (Mapk1, Mapk8) and the microglial "
"NF-κB/apoptosis targets (Nfkb1, Bax, Casp3, Casp8, Mapk14); luteolin and apigenin additionally converged on "
"Pparg in excitatory neurons and on the purple module; rosmarinic acid uniquely mapped the antioxidant genes "
"Sod1, Sod2, Cat, Gpx1, Nqo1 and Hmox1; and perilla ketone contributed the hypoxia/angiogenic targets Hif1a, "
"Vegfa, Akt1 and Mtor together with Mmp9. The layer-consistency test then decides which of these layer-level "
"results are supported and how the others are judged: the cell-type layer exceeded its random-set null "
"(concentration P = 0.0001; purity P = 0.0002), so the cell-type convergence of the target set is statistically "
"supported. By contrast, the module-level target concentration test did not exceed random expectation (P = 0.659); "
"because only four target–module links entered the test, this non-significance is reported as not evaluable "
"rather than as a declined claim, and although the Hmox1–blue Nrf2 module was engaged by multiple constituents, "
"it is therefore retained as a co-expression association rather than as statistically supported convergence. In "
"short, the three layers jointly support the cell-type-resolved mapping; the module layer is reported as not "
"evaluable and the trajectory layer as declined, and the full set of outcomes is reported alongside the supported "
"ones in Section 3.9.")

# ========== C级：3.8 正文补引 Supplementary Table S1 ==========
replace_span(doc.paragraphs[91],
"perilla aldehyde and perilla ketone are not represented in the database.",
"perilla aldehyde and perilla ketone are not represented in the database (Supplementary Table S1).")

# ========== A级：3.9 三分法改写 ==========
set_para(94,
"Three results are reported with their judgment attached, because the judgment is the output: every claim is "
"graded as supported, declined or not evaluable. First, the module layer is reported as not evaluable rather "
"than as a declined claim. Only four target–module links entered the concentration test, because 18 of the 23 "
"targets were not retained in the 2,000-gene network; with four genes against an 11-label space the random-set "
"test has little resolving power, and its non-significance (P = 0.659) therefore indicates that the layer cannot "
"be assessed on this input rather than that module-level convergence is absent; the Hmox1–blue association is "
"consequently retained as a co-expression context and not as supported convergence. Second, the trajectory layer "
"is reported as a declined claim: pseudotime was uncorrelated with injury day across all ten lineages (rho between "
"−0.006 and 0.007; pooled rho = 0.001), and with 445,699 nucleus–lineage assignments behind the test this absence "
"of correlation is a genuine negative result, so trajectory position is not a disease stage and the trajectory "
"layer contributes topology only. Third, of the 22 significant cell-type associations, 11 had effect sizes below "
"1.2 and one target (Mmp9) was not enriched at all (fold 1.00, P = 0.546); under the pre-defined effect-size tiers "
"these associations are declined as specificity claims. Under the conventions described in the Introduction, all "
"three of these results would have been reported as positive: the forced module assignment would have produced a "
"convergence, the trajectory would have been described as mirroring recovery, and the eleven weak associations "
"would have been counted as specificities.")

# ========== A级：讨论首段三分法口径 ==========
set_para(96,
"In this integrative analysis, a 23-gene compound-target set was projected onto the cell types, co-expression "
"modules and transcription-factor regulons of the CNP0006428 ICH recovery atlas, with every score defined a "
"priori and every cell-type preference tested by a pseudobulk sample-level paired analysis across the atlas's "
"independent biological units. The most informative output of this analysis is not the convergence it reports "
"but the convergence it declines to report. Of the three layers, only the cell-type layer exceeded its own null: "
"the concentration of the mapped targets on their cell types was incompatible with a random-set null "
"(concentration P = 0.0001, the minimal attainable value at B = 10,000; purity P = 0.0002). The other two layers "
"carry different judgments, and the difference is itself part of the output: the trajectory layer is reported as "
"a declined claim, because pseudotime was uncorrelated with injury day (rho = 0.001) across 445,699 "
"nucleus–lineage assignments; the module layer is reported as not evaluable, because only four target–module "
"links entered its concentration test (P = 0.659) and the test has little resolving power at that input. The "
"framework's positive result is therefore carried by the layer whose inference is anchored in the independent "
"biological units of the atlas, and its declined and not-evaluable outcomes are reported with equal prominence, "
"because they are the evidence that the rules can refuse a conclusion and can say when a test cannot decide.")

# ========== A级：讨论"与现行做法差异"段的模块层句 ==========
replace_span(doc.paragraphs[97],
"under the native-kME rule it remains a co-expression context that fails its own random-set null (P = 0.659).",
"under the native-kME rule it remains a co-expression context, and the module-layer concentration test is not "
"evaluable on this input: with only four target–module links against an 11-label space, its non-significance "
"(P = 0.659) reflects limited resolving power rather than an absent convergence.")

# ========== A级：讨论方法边界段的中心预测表述 ==========
replace_span(doc.paragraphs[99],
"it is the methodological prediction that the three rules will make the module layer and the trajectory layer fail their own null hypotheses.",
"it is the methodological prediction that the three rules will separate the layers that can be tested from those "
"that cannot pass: the trajectory layer declining its null and the module layer proving not evaluable on its input.")

# ========== A级：讨论示例段（Nrf2–Hmox1）模块层句 ==========
replace_span(doc.paragraphs[100],
"but because module-level target concentration did not exceed random expectation (P = 0.659), the blue module is retained as a co-expression context rather than reported as statistically supported convergence.",
"but because the module-layer concentration test is not evaluable on this input (only four target–module links; "
"P = 0.659), the blue module is retained as a co-expression context rather than reported as statistically "
"supported convergence.")

# ========== A级：结论三分法口径 ==========
set_para(107,
"We set out three rules for projecting compound target sets onto single-cell atlases and tested them on a "
"public atlas of the recovering haemorrhagic brain. With every score defined a priori, inference anchored in "
"the 24 independent biological units of the CNP0006428 atlas and significance interpreted only within pre-defined "
"effect-size tiers, a 23-gene test set was projected onto nine cell types, eleven co-expression modules and 72 "
"regulons. The rules produce a graded output rather than a single convergence claim: the cell-type layer passed "
"its random-set null, the trajectory layer is reported as a declined claim because pseudotime was uncorrelated "
"with injury day (rho = 0.001), and the module layer is reported as not evaluable because only four "
"target–module links entered its test (P = 0.659); of 22 significantly enriched targets, 3 were strong, 8 "
"moderate and 11 weak, and one target was not enriched at all. These results provide a transferable procedure "
"that states in advance which claims it will accept, reports the claims it rejects alongside those it supports, "
"and says when a test cannot decide; the same rules can be applied to any annotated compound-target list and any "
"single-cell atlas, and the perilla constituents served here only as the test set that exercised them.")

# ========== C级：Table S2 校核：Navie → Naive（全部 naive 行） ==========
n_navie = 0
for row in doc.tables[4].rows:
    for cell in row.cells:
        for p in cell.paragraphs:
            if "Navie" in "".join(r.text for r in p.runs):
                global_replace(p, [("Navie", "Naive")])
                n_navie += 1
print("Navie fixed in", n_navie, "cells")

# ========== C级：拼写统一美式（正文段落 0–117 + 全部表格单元格；参考文献标题不改动） ==========
SPELL_PAIRS = [
    ("haemorrhagic", "hemorrhagic"),
    ("haemorrhage", "hemorrhage"),
    ("programmes", "programs"),
    ("programme", "program"),
]
n_spell = 0
for p in doc.paragraphs[:118]:
    before = "".join(r.text for r in p.runs)
    global_replace(p, SPELL_PAIRS)
    after = "".join(r.text for r in p.runs)
    if before != after:
        n_spell += 1
for tbl in doc.tables:
    for row in tbl.rows:
        for cell in row.cells:
            for p in cell.paragraphs:
                global_replace(p, SPELL_PAIRS)
print("spelling-normalized paragraphs:", n_spell)

# ========== C级：撤除 Table 4 空表题，CMap 表体移入补充表 S1 之下 ==========
# 注意：必须在所有基于索引的 set_para/replace_span 与遍历操作完成后执行，
# 因为删除段落 [92] 会使后续段落索引整体前移。此处使用段落对象引用，不受索引影响。
ref_tab4_caption = doc.paragraphs[92]      # "Table 4 ..." 标题段
ref_s1_caption = doc.paragraphs[162]       # "Table S1 ..." 补充表标题段
tbl_cmap = doc.tables[3]._tbl              # CMap 表体（5x7）
ref_s1_caption._p.addnext(tbl_cmap)        # 移入补充表 S1 标题之后（lxml 自动从原位置移除）
ref_tab4_caption._p.getparent().remove(ref_tab4_caption._p)  # 删除 Table 4 标题段

doc.save(DST)
print("saved:", DST)
print("paragraphs:", len(doc.paragraphs), "tables:", len(doc.tables))
print("abstract word count:", len(ABSTRACT_211.split()))
