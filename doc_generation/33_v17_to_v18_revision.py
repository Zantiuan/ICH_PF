# -*- coding: utf-8 -*-
# ============================================================
# V17 → V18：按本轮意见逐条修改 + JEP 投稿格式整体润色
#
# 修改清单：
#   [题名]    Perilla frutescens targets → target genes（严谨化）
#   [题名页]  占位符改为可填写字段
#   [摘要]    结构式（Background/Methods/Results/Conclusions）重写，
#             压缩至 ≤250 词，时间动态只写 3.6 显著 9 基因（7 降 2 升）
#   [关键词]  8 个 → 7 个（JEP 要求 1–7），hemorrhage → haemorrhage
#   [Highlights] 新增
#   [2.8]     B = 1,000 → 10,000；加检验说明（标签集中度、标签宇宙、P 地板值）
#   [2.9]     混合模型补 design 说明（phase 为动物间比较、与鼠随机截距完全混叠）
#   [3.2]     "strongly enriched" → "consistently, though mostly moderately, enriched"
#   [3.5]     删除被零相关否掉的时间断言整句；伪时间定位收到拓扑层面
#   [Figure 8] 图题删除 "progression from acute injury ... to resolution" 断言
#   [3.6]     补动物间比较说明 + 每鼠取值与动物间 SD 报告
#   [3.7]     模块层 P = 0.645 → 0.659（B=10000 新值）
#   [Discussion] 细胞类型层 P = 0.001 → 0.0001/0.0002（B=10000 新值）
#   [Limitations] 加动物间比较与伪时间定性两条
#   [Conclusion] "9 cell types, 11 modules and 72 regulons" →
#               "9 cell types and 72 regulons, and — for the 5 targets
#               retained in the network — 11 candidate modules"
#   [Data availability] Zenodo 存稿声明（DOI 占位，待创建）
#   [参考文献 [5]] Front Pharmacol 2020 → 2019
#   [Declarations] 新增：Funding / Conflict / Ethics / CRediT / AIGC
#   [Acknowledgements] 新增
#   [Supplementary] 新增 Table S2（每鼠靶基因表达取值）
#   [全局]    body 部分 hemorrhage → haemorrhage 拼写统一
# ============================================================
import csv
from docx import Document

SRC = "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V17.docx"
DST = "C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V18.docx"
CSV_PER_MOUSE = "E:/ich_rehab_sc/results/per_mouse_target_expression.csv"

doc = Document(SRC)
paras = doc.paragraphs  # 元素级引用：插入新段落后仍指向原段落，不受索引位移影响

def para_text(p):
    return "".join(r.text for r in p.runs)

def replace_span(p, old, new):
    """段落内子串替换，保留各 run 的格式（逐 run 分配替换文本）。"""
    runs = list(p.runs)
    full = "".join(r.text for r in runs)
    idx = full.find(old)
    if idx < 0:
        raise AssertionError(f"未找到待替换文本: {old[:60]!r} in {full[:80]!r}")
    end = idx + len(old)
    # 情形一：old 完整落在单个 run 内
    pos = 0
    for r in runs:
        rs, re_ = pos, pos + len(r.text)
        if rs <= idx and re_ >= end:
            r.text = r.text[:idx - rs] + new + r.text[end - rs:]
            return
        pos = re_
    # 情形二：old 跨多个 run
    pos = 0
    inserted = False
    new_texts = []
    for r in runs:
        rs, re_ = pos, pos + len(r.text)
        if re_ <= idx or rs >= end:
            new_texts.append(r.text)            # 不重叠：保留
        else:
            pre = r.text[:max(0, idx - rs)] if rs < idx else ""
            post = r.text[max(0, end - rs):] if re_ > end else ""
            if not inserted:
                new_texts.append(pre + new + post)
                inserted = True
            else:
                new_texts.append(pre + post)
        pos = re_
    if not inserted:
        raise AssertionError("替换逻辑异常：未插入新文本")
    for r, t in zip(runs, new_texts):
        r.text = t

def set_para(p, text):
    """整段替换，保留首个 run 的格式（粗体等）。"""
    if p.runs:
        p.runs[0].text = text
        for r in p.runs[1:]:
            r.text = ""
    else:
        p.add_run(text)

def find_para(prefix):
    for i, p in enumerate(paras):
        if p.text.strip().startswith(prefix):
            return i
    raise AssertionError(f"未找到段落: {prefix}")

# ---------- 1. 题名 ----------
i = find_para("Cell-type-, module- and regulon-resolved mapping")
set_para(paras[i],
    "Cell-type-, module- and regulon-resolved mapping of Perilla frutescens "
    "target genes in the recovering mouse brain after intracerebral haemorrhage")

# ---------- 2. 题名页占位符 ----------
i = find_para("[Author names")
set_para(paras[i], "Authors:")
i = find_para("[Affiliations")
set_para(paras[i], "Affiliations:")
i = find_para("[Corresponding author")
set_para(paras[i], "Corresponding author:")

# ---------- 3. 摘要（结构式重写，≤250 词）----------
ABSTRACT = (
"Background: Intracerebral haemorrhage (ICH) carries high mortality and long-term "
"disability, and no therapy specifically promotes functional recovery after the acute "
"phase. Perilla frutescens and its active components have anti-inflammatory and "
"antioxidant neuroprotective activities, but their cell-type, module and regulatory "
"targets in the post-ICH brain remain uncharacterized. "
"Methods: We re-analyzed the CNP0006428 single-nucleus RNA-seq atlas of a "
"collagenase-induced ICH mouse model spanning six time points from naive to day 28 "
"(72 samples; 144,724 nuclei). After Harmony-based integration and annotation into "
"nine cell types, the 23 target genes of five perilla components were mapped onto cell "
"types (log-normalized mean expression), hdWGCNA modules (kME) and SCENIC regulons "
"(membership) under a priori score definitions, and cell-type specificity was tested "
"by pseudobulk sample-level paired analysis across 24 independent biological units "
"(BH-FDR). "
"Results: hdWGCNA yielded 11 co-expression modules, SCENIC 72 regulons and Slingshot "
"10 trajectories. Twenty-two of the 23 targets showed significant cell-type "
"enrichment (fold 1.00\u20135.52), with graded effect sizes (3 strong, 8 moderate, "
"11 weak), converging on microglial NF-\u03bB/apoptosis, neuronal MAPK, endothelial "
"redox and astrocyte survival programs; Hmox1 mapped to the Nrf2-associated blue "
"module. Nine targets showed significant phase differences between the acute and "
"recovery phases: seven declined (Mapk1, Mapk8, Sod2, Cdkn1a, Hif1a, Mtor, Casp8) and "
"two increased (Nqo1, Cat). "
"Conclusions: This cell-type-resolved triple mapping provides a statistically tested, "
"hypothesis-generating blueprint for perilla-based intervention in ICH recovery and "
"prioritizes microglial NF-\u03bB signalling as the primary convergent target for "
"experimental validation."
)
wc = len(ABSTRACT.split())
assert wc <= 250, f"摘要 {wc} 词，超过 JEP 250 词上限"
i = find_para("Intracerebral hemorrhage (ICH) carries high mortality")
set_para(paras[i], ABSTRACT)
print(f"摘要重写完成，词数 = {wc}")

# ---------- 4. 关键词（8 → 7，拼写统一）----------
i = find_para("Keywords:")
set_para(paras[i],
"Keywords: intracerebral haemorrhage; recovery phase; single-nucleus RNA sequencing; "
"Perilla frutescens; hdWGCNA; SCENIC; pseudotime trajectory")

# ---------- 5. Highlights（插在 1. Introduction 之前）----------
anchor_i = find_para("1. Introduction")
anchor = paras[anchor_i]
hl_head = anchor.insert_paragraph_before("Highlights")
hl_head.style = anchor.style
HL = [
"Re-analysis of a public intracerebral haemorrhage recovery snRNA-seq atlas with hdWGCNA, SCENIC and Slingshot.",
"A priori triple mapping of 23 Perilla frutescens target genes onto cell types, co-expression modules and regulons.",
"22 of 23 targets show significant, effect-size-graded cell-type enrichment.",
"Nine targets show significant acute-to-recovery phase shifts, converging on microglial NF-\u03bB signalling.",
"Hypothesis-generating mapping study; temporal comparisons are between animals, and pseudotime reflects transcriptional-state continuity rather than injury timing.",
]
for t in HL:
    anchor.insert_paragraph_before("\u2022 " + t)

# ---------- 6. 2.8 集中度检验（B 提到 10000 + 说明）----------
i = find_para("To test whether the mapped targets were mutually consistent")
replace_span(paras[i], "(B = 1,000 permutations)", "(B = 10,000 permutations)")
replace_span(paras[i],
"empirical P values were computed as (1 + number of null values greater than or equal "
"to the observed value) / (B + 1).",
"empirical P values were computed as (1 + number of null values greater than or equal "
"to the observed value) / (B + 1), so that the minimal attainable P value is "
"1/(B + 1) = 1/10,001. The test should be read with its scope in mind: it quantifies "
"label concentration against a transcriptome-wide null, the label universe spans all "
"genes in the respective network rather than being restricted to the mapped targets, "
"and it speaks to the non-random convergence of the target sets on their mapped "
"labels rather than to any specific biological hypothesis about those labels.")

# ---------- 7. 2.9 混合模型设计说明 ----------
i = find_para("To test whether each target gene was significantly enriched")
replace_span(paras[i],
"each with a random intercept for mouse to account for within-mouse correlation; P "
"values were derived from t-tests of the fixed-effect estimates.",
"each with a random intercept for mouse to account for the non-independence of the "
"two brain regions sampled within each mouse; because each mouse was sampled at only "
"one time point, the phase (or injury-day) effect constitutes a between-animal "
"comparison that is fully confounded with the mouse random intercept, and P values "
"were derived from t-tests of the fixed-effect estimates.")

# ---------- 8. 3.2 首句措辞 ----------
i = find_para("The log-normalized mean expression of the 23 target genes")
replace_span(paras[i],
"Inflammatory and apoptotic regulators were strongly enriched in microglia:",
"Inflammatory and apoptotic regulators were consistently, though mostly moderately, "
"enriched in microglia:")

# ---------- 9. 3.5 时间断言删除 + 拓扑定位 ----------
i = find_para("Slingshot resolved 10 trajectories")
replace_span(paras[i],
"The trajectory structure is nevertheless descriptively consistent with the temporal "
"sequence of ICH recovery: the skeleton plot (Figure 7) shows the branching topology "
"with the shared trunk, and the timepoint-colored UMAP (Figure 8) shows the pseudotime "
"progression of nuclei across the recovery timeline.",
"Because pseudotime was not synchronized with injury time (see above), the trajectory "
"analysis is interpreted here at the level of topology rather than timing: the "
"skeleton plot (Figure 7) shows the branching structure of the lineages with their "
"shared trunk, and the timepoint-colored UMAP (Figure 8) displays the pseudotime "
"distribution of nuclei sampled at the six time points.")
replace_span(paras[i],
" The cell-type composition of individual trajectories further indicated that "
"microglial and endothelial targets act predominantly during the acute-inflammation "
"phase, whereas oligodendrocyte- and astrocyte-associated targets dominate the later "
"remodeling phase, consistent with the temporal dynamics of neuroinflammation and "
"myelin repair reported for this atlas[3].",
"")

# ---------- 10. Figure 8 图题 ----------
i = find_para("Figure 8 UMAP colored by Slingshot pseudotime")
set_para(paras[i],
"Figure 8 UMAP colored by Slingshot pseudotime, with nuclei sampled at the six time "
"points (naive, day 1, day 3, day 7, day 14 and day 28).")

# ---------- 11. 3.6 动物间比较 + 每鼠取值与动物间 SD ----------
i = find_para("To address the recovery-phase framing directly")
replace_span(paras[i],
"with linear mixed-effects models including a fixed phase effect and a random "
"intercept for mouse (Figure 9). Nine of the 23 targets",
"with linear mixed-effects models including a fixed phase effect and a random "
"intercept for mouse (Figure 9). Because each mouse was sampled at only one time "
"point, the phase comparison is between animals rather than within animals, and the "
"mouse random intercept is fully confounded with the phase effect; to allow the "
"phase differences to be weighed against the actual between-animal variability, the "
"per-mouse expression values and the between-animal standard deviations (SD) of "
"every target are reported alongside the model estimates (Supplementary Table S2). "
"Nine of the 23 targets")
replace_span(paras[i],
"and should therefore be interpreted as descriptive observations only.",
"and should therefore be interpreted as descriptive observations only. For the nine "
"significant genes, the absolute phase difference was on average about twice the "
"between-animal SD (1.6\u20133.8 times the mean of the acute- and recovery-phase SD), "
"whereas for most of the non-significant genes the between-animal SD was comparable "
"to or larger than the phase difference (e.g., Nfkb1: difference 0.019 versus "
"acute- and recovery-phase SD of 0.070 and 0.073; Vegfa: 0.003 versus 0.033 and "
"0.029), indicating that the lack of significance for these genes is at least partly "
"attributable to between-animal variability. The estimates of the complementary "
"time-trend model are likewise between-animal.")

# ---------- 12. 3.7 模块层 P 值更新 ----------
i = find_para("Combining the three layers, the analysis produced 89 association instances")
replace_span(paras[i], "(P = 0.645)", "(P = 0.659)")

# ---------- 13. Discussion 细胞类型层 P 值更新 ----------
i = find_para("In this integrative snRNA-seq analysis of the CNP0006428")
replace_span(paras[i], "(concentration P = 0.001)",
"(concentration P = 0.0001, the minimal attainable value at B = 10,000, and purity "
"P = 0.0002)")

# ---------- 14. 限制段：动物间比较 + 伪时间定性 ----------
i = find_para("Positioning and limitations.")
replace_span(paras[i],
"Second, although the dataset includes two biological replicates (mice) per time "
"point, the longitudinal structure ties each time point to the model system, and "
"pseudobulk-level replication should be considered in follow-up work.",
"Second, although the dataset includes two biological replicates (mice) per time "
"point, each animal was sampled at only one time point, so the temporal comparison "
"is between animals rather than within animals and individual differences cannot be "
"excluded; the longitudinal structure ties each time point to the model system, and "
"pseudobulk-level replication should be considered in follow-up work.")
replace_span(paras[i],
"Finally, the mapping is descriptive of the mouse recovery brain",
"Sixth, pseudotime reflects a continuum of transcriptional states rather than injury "
"timing, and the absence of correlation between pseudotime and injury day means that "
"trajectory position cannot be interpreted as a temporal stage of ICH recovery. "
"Finally, the mapping is descriptive of the mouse recovery brain")

# ---------- 15. 结论句与 2.4 对齐 ----------
i = find_para("By integrating hdWGCNA, SCENIC and Slingshot analyses")
replace_span(paras[i],
"onto nine cell types, 11 co-expression modules and 72 regulons",
"onto nine cell types and 72 regulons, and \u2014 for the 5 targets retained in the "
"network \u2014 11 candidate modules")

# ---------- 16. 数据可得性：Zenodo ----------
i = find_para("The snRNA-seq dataset analyzed in this study")
replace_span(paras[i],
"are available from the corresponding author upon reasonable request; all analyses",
"have been deposited in Zenodo (DOI: 10.5281/zenodo.XXXXXXXXXX; the record is being "
"created and the final DOI will be inserted upon deposition); all analyses")

# ---------- 17. 参考文献 [5] 年份 ----------
i = find_para("[5] Tan X, Zhu M, Zhou L")
replace_span(paras[i], "Front Pharmacol. 2020;10:1551", "Front Pharmacol. 2019;10:1551")

# ---------- 18. Acknowledgements（插在 Data availability 之前）----------
anchor_i = find_para("Data availability")
anchor = paras[anchor_i]
ack_head = anchor.insert_paragraph_before("Acknowledgements")
ack_head.style = anchor.style
anchor.insert_paragraph_before(
"[To be completed before submission \u2014 acknowledge technical assistance, "
"discussion, or other contributions not covered by the funding statement.]")

# ---------- 19. Declarations（插在 References 之前）----------
anchor_i = find_para("References")
anchor = paras[anchor_i]
dec_head = anchor.insert_paragraph_before("Declarations")
dec_head.style = anchor.style
DECL = [
"Funding: [To be completed \u2014 state all sources of funding, or state that the "
"work received no specific funding from any public, commercial or non-profit funding "
"agency.]",
"Conflict of interest: The authors declare that they have no known competing "
"financial interests or personal relationships that could have influenced the work "
"reported in this paper.",
"Ethics statement: This study is a computational re-analysis of a publicly available "
"single-nucleus RNA-seq dataset (CNGB accession CNP0006428); no new animal or human "
"experiments were performed. The original dataset was generated under the "
"institutional ethics approval documented by Chen et al.[3], and this re-analysis did "
"not involve human participants.",
"CRediT authorship contribution statement: [To be completed \u2014 e.g., "
"Conceptualization, Methodology, Software, Formal analysis, Writing \u2013 original "
"draft, Writing \u2013 review & editing, with the contribution of each author.]",
"Declaration of generative AI in the writing process: During the preparation of this "
"manuscript the authors used AI-assisted language-editing tools to improve readability. "
"The authors reviewed and edited all content and take full responsibility for the "
"content of the published article.",
]
for t in DECL:
    anchor.insert_paragraph_before(t)

# ---------- 20. 拼写统一：hemorrhage → haemorrhage（原正文 0–98 段，不动文献与附录）----------
n_sp = 0
for i in range(0, 99):
    if "hemorrhage" in paras[i].text:
        while "hemorrhage" in paras[i].text:
            try:
                replace_span(paras[i], "hemorrhage", "haemorrhage")
            except AssertionError:
                break
        n_sp += 1
print(f"拼写统一段落数 = {n_sp}")

# ---------- 21. Supplementary Table S2（每鼠取值）----------
rows = []
with open(CSV_PER_MOUSE, newline="", encoding="utf-8-sig") as f:
    for rec in csv.DictReader(f):
        rows.append([rec["gene"], rec["mouse"], rec["tp"], rec["phase"],
                     f"{float(rec['expr']):.3f}"])
order = {"naive": 0, "D1": 1, "D3": 2, "D7": 3, "D14": 4, "D28": 5}
rows.sort(key=lambda r: (r[0], order.get(r[2], 99), r[1]))

doc.add_paragraph("Table S2. Per-mouse expression values of the 23 target genes. For "
"each gene, the log-normalized mean expression (mean of the two brain regions, "
"technical replicates averaged) is given for each of the 12 mice, together with the "
"sampled time point and phase; these values underlie the between-animal standard "
"deviations reported in Section 3.6.")
table = doc.add_table(rows=1 + len(rows), cols=5)
try:
    table.style = "Table Grid"
except Exception:
    pass
hdr = ["Gene", "Mouse", "Time point", "Phase", "Expression (log-normalized mean)"]
for j, h in enumerate(hdr):
    table.rows[0].cells[j].text = h
for i_r, r in enumerate(rows, start=1):
    for j, v in enumerate(r):
        table.rows[i_r].cells[j].text = v
print(f"Table S2 写入 {len(rows)} 行")

doc.save(DST)
print("已保存:", DST)

# ---------- 验证 ----------
doc2 = Document(DST)
full = "\n".join(p.text for p in doc2.paragraphs)
must_absent = [
    "strongly enriched in microglia",
    "The cell-type composition of individual trajectories further indicated",
    "progression from acute injury (days 1\u20133)",
    "upon reasonable request",
    "Front Pharmacol. 2020;10:1551",
    "B = 1,000 permutations",
    "(P = 0.645)",
    "(concentration P = 0.001)",
    "11 co-expression modules and 72 regulons",
    "[Author names",
]
must_present = [
    "target genes in the recovering mouse brain after intracerebral haemorrhage",
    "consistently, though mostly moderately, enriched",
    "between animals rather than within animals",
    "10,000 permutations",
    "1/10,001",
    "Front Pharmacol. 2019;10:1551",
    "(P = 0.659)",
    "P = 0.0001",
    "for the 5 targets retained in the network",
    "pseudotime reflects a continuum of transcriptional states rather than injury timing",
    "Highlights",
    "Acknowledgements",
    "Declarations",
    "Table S2",
]
ok = True
for s in must_absent:
    if s in full:
        print("❌ 残留:", s); ok = False
for s in must_present:
    if s not in full:
        print("❌ 缺失:", s); ok = False
abs_p = [p.text for p in doc2.paragraphs
         if p.text.startswith("Background: Intracerebral")][0]
print(f"V18 摘要词数 = {len(abs_p.split())}")
print(f"段落总数 = {len(doc2.paragraphs)}，表格数 = {len(doc2.tables)}")
print("验证通过" if ok else "验证存在问题")
