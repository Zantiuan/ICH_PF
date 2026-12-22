# -*- coding: utf-8 -*-
"""V6 -> V7: 加回精简版 CMap 章节，定位为"探索性化合物连接性筛查"。
修正三处事实错误（signature 口径、CLUE 全库、两条 apigenin 记录差异），
补二项检验与 BH-FDR，处理 Nfkb1 内部冲突，表 4 移补充材料，
摘要与结论保持无 CMap（不写成验证/辩解）。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V6.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V7.docx'

d = Document(SRC)
ps = d.paragraphs

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def insert_before(target, text, style=None):
    p = target.insert_paragraph_before(text)
    if style:
        p.style = style
    return p

def insert_after(para, text, style=None):
    new_p = OxmlElement('w:p')
    para._element.addnext(new_p)
    p = Paragraph(new_p, para._parent)
    if text:
        p.add_run(text)
    if style:
        p.style = style
    return p

def set_table_borders(table):
    tbl = table._tbl
    tblPr = tbl.tblPr
    borders = OxmlElement('w:tblBorders')
    for edge in ('top','left','bottom','right','insideH','insideV'):
        el = OxmlElement('w:'+edge)
        el.set(qn('w:val'), 'single')
        el.set(qn('w:sz'), '4')
        el.set(qn('w:space'), '0')
        el.set(qn('w:color'), '000000')
        borders.append(el)
    tblPr.append(borders)

# ---------- 1. 方法 2.10（插入在 "3. Results" 之前）----------
p_results = find('3. Results')
# 先插正文，再插标题（保证顺序：标题 -> 正文 -> Results）
body_210 = ('To provide a compound-level, orthogonal assessment of the mapped target programme, a bidirectional '
            'Connectivity Map (CMap) reverse matching was performed. The query signature comprised 23 '
            'up-regulated target genes together with 33 down-regulated genes (the strongest cell-level '
            'negatively correlated human orthologues), submitted as Entrez gene IDs against the CLUE reference '
            'database (L1000 dataset; Touchstone and Discovery panels; 476,251 perturbation signatures). '
            'Connectivity was scored by the tau statistic, and perturbations of the five perilla components were '
            'identified by registry name. Direction was interpreted against a pre-registered rule (positive tau = '
            'signature mimicry; negative tau = signature suppression; near-median tau = no connectivity), and '
            'cross-cell-line consistency was assessed by binomial testing with Benjamini\u2013Hochberg FDR '
            'correction.')
p_body = insert_before(p_results, body_210)
insert_before(p_body, '2.10 Connectivity Map reverse matching', style='Heading 2')

# ---------- 2. 结果 3.8（插入在 "4. Discussion" 之前）----------
p_disc = find('4. Discussion')
# 先插表题，再插正文，再插标题（顺序：标题 -> 正文 -> 表题 -> Discussion）
cap_38 = 'Table 4 Connectivity Map screening of the perilla query signature (provided in the Supplementary Material)'
p_cap = insert_before(p_disc, cap_38)
body_38 = ('Connectivity Map reverse matching returned records for three of the five perilla components; '
           'perilla aldehyde and perilla ketone are not represented in the database. Of the two apigenin records, '
           'BRD-K12057390 showed strong negative connectivity in 7 of 13 cell lines (tau below the 10th percentile; '
           'e.g., A375, tau = \u22120.52), a rate significantly above chance (binomial test, P = 9.9 \u00d7 10\u207b\u2075; '
           'BH-FDR = 3.0 \u00d7 10\u207b\u2074). The second apigenin record (BRD-K01493881) showed mixed direction '
           '(three strongly negative and five strongly positive cell lines) without statistical support, and '
           'luteolin had too few cell lines (n = 2) for directional inference. Rosmarinic acid showed predominantly '
           'positive connectivity, opposite to the suppression hypothesis. Overall, the screening yielded a single '
           'statistically supported but cell-line-dependent signal and is therefore reported as an exploratory, '
           'hypothesis-generating check rather than a validation; cell-line-level tau values are provided in '
           'Supplementary Table S1.')
p_body38 = insert_before(p_cap, body_38)
insert_before(p_body38, '3.8 Exploratory Connectivity Map screening', style='Heading 2')

# ---------- 3. 讨论 CMap 定位段（插入在 "Safety consideration for perilla ketone." 之前）----------
p_safety = find('Safety consideration for perilla ketone.')
disc_cmap = ('As an exploratory compound-level check, Connectivity Map screening was deliberately positioned as '
             'hypothesis generation rather than validation. The query signature is a composite of the 23 mapped '
             'targets spanning inflammatory, apoptotic, hypoxic, antioxidant and repair programmes, so a negative '
             'connectivity reflects a compound transcriptional response opposite to this composite programme '
             'rather than a specific suppression of any single gene (such as Nfkb1). The single statistically '
             'supported signal (apigenin, one of two registry records) was cell-line-dependent, and the '
             'direction-inconsistent or reversed results for the remaining components underscore that '
             'compound-level transcriptional support in this context remains equivocal and requires disease-relevant '
             'experimental follow-up.')
insert_before(p_safety, disc_cmap)

# ---------- 4. 局限性：插入 Fifth（CMap），Finally 顺延 ----------
p_lim = find('Positioning and limitations.')
old_finally = ('Finally, the mapping is descriptive of the mouse recovery brain and requires validation in '
              'human ICH tissue before clinical translation.')
new_lim = ('Fifth, the exploratory Connectivity Map screening was conducted in immortalized cell lines and is '
           'subject to cell-line-dependent directionality and context mismatch with the in vivo ICH recovery brain; '
           'two of the five components were absent from the database and the remaining results were mixed, so the '
           'screening serves only to generate hypotheses and does not provide compound-level transcriptional '
           'support. Finally, the mapping is descriptive of the mouse recovery brain and requires validation in '
           'human ICH tissue before clinical translation.')
# 替换 run 文本
done = False
for r in p_lim.runs:
    if old_finally in r.text:
        r.text = r.text.replace(old_finally, new_lim)
        done = True
        break
if not done:
    # 可能分散在多个 run，整段重建
    p_lim.clear()
    p_lim.add_run(new_lim)
assert done or p_lim.text.strip().endswith('human ICH tissue before clinical translation.'), 'limitations edit failed'

# ---------- 5. 参考文献 [39]（Subramanian 2017，加在 [38] 之后）----------
p_38 = find('[38] Lee H')
ref39 = ('[39] Subramanian A, Narayan R, Corsello SM, et al. A next generation Connectivity Map: L1000 platform '
         'and the first 1,000,000 profiles. Cell. 2017;171(6):1437\u20131452. DOI: 10.1016/j.cell.2017.10.049')
insert_after(p_38, ref39)

# ---------- 6. 补充材料小节 + 表 4（文末）----------
insert_after(d.paragraphs[-1], 'Supplementary Material', style='Heading 1')
sup_intro = ('Table S1. Connectivity Map screening of the perilla query signature. Cell-line-level connectivity '
             'summary for the matched perilla components (apigenin, luteolin, rosmarinic acid). Query signature: '
             '23 up-regulated target genes + 33 down-regulated genes; CLUE database (L1000), 476,251 perturbation '
             'signatures. Connectivity measured by tau; strong negative = tau below the 10th percentile; strong '
             'positive = tau above the 90th percentile. Binomial test P and Benjamini\u2013Hochberg FDR across '
             'components.')
insert_after(d.paragraphs[-1], sup_intro)

headers = ['Component', 'CMap pert_id', 'Cell lines (n)', 'Strong negative (<10th pct)',
           'Strong positive (>90th pct)', 'Binomial P', 'BH-FDR']
rows_data = [
    ['apigenin', 'BRD-K12057390', '13', '7', '0', '9.9 \u00d7 10\u207b\u2075', '3.0 \u00d7 10\u207b\u2074'],
    ['apigenin', 'BRD-K01493881', '16', '3', '5', '0.211', '0.316'],
    ['luteolin', 'BRD-K05236810', '2', '1', '1', 'NA', 'NA'],
    ['rosmarinic acid', 'BRD-K20313525', '13', '1', '3', '0.746', '0.746'],
]
table = d.add_table(rows=1 + len(rows_data), cols=len(headers))
for j, h in enumerate(headers):
    table.rows[0].cells[j].text = h
for i, rd in enumerate(rows_data, start=1):
    for j, v in enumerate(rd):
        table.rows[i].cells[j].text = v
set_table_borders(table)

d.save(DST)
print('V7 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
