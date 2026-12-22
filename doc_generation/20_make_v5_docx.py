# -*- coding: utf-8 -*-
"""V4 -> V5: 整合 CMap 反向匹配结果（审稿断点3 化合物特异性）"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V4.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V5.docx'

d = Document(SRC)

def find_para(prefix, exact=False):
    for p in d.paragraphs:
        t = p.text.strip()
        if (exact and t == prefix) or (not exact and t.startswith(prefix)):
            return p
    raise ValueError('anchor not found: ' + prefix)

def replace_in_runs(para, old, new):
    for r in para.runs:
        if old in r.text:
            r.text = r.text.replace(old, new)
            return True
    return False

# ---------- 1. Methods: 2.10（插在 "3. Results" 之前）----------
anchor = find_para('3. Results', exact=True)
anchor.insert_paragraph_before(
    '2.10 Connectivity Map reverse matching', style='Heading 2')
methods_text = (
    'To provide an orthogonal, compound-level assessment of the component\u2013target '
    'associations, we performed a reverse matching of the perilla query signature against the '
    'Connectivity Map (CMap) reference database[39]. The 23 mouse target genes were converted to '
    'their human ortholog symbols (HGNC) and submitted as a single \u201cup\u201d gene-expression '
    'signature to the CMap API (clue.io) using the L1000 data type and the Touchstone reference '
    'dataset, which comprises connectivity profiles of 8,798 reference perturbations across '
    'immortalized human cell lines. Connectivity between the query and each reference perturbation '
    'is quantified by the tau metric, which summarizes the strength and direction of the similarity '
    'between the two signatures; positive tau indicates a transcriptomic profile similar to the '
    'query signature, whereas negative tau indicates an inverse profile. Each perilla component was '
    'matched to its CMap perturbation identifier (pert_id) through the CMap perturbation registry by '
    'compound name; components without a registered perturbation, or whose perturbation lacks a '
    'connectivity record in the current build, were reported as non-matched. To avoid circularity, no '
    'separate significance threshold was applied to the query signature itself; instead, the tau of '
    'each matched component was reported with its global rank and percentile within the distribution '
    'of all 8,798 database perturbations.')
anchor.insert_paragraph_before(methods_text)

# ---------- 2. Results: 3.8（插在 "4. Discussion" 之前）----------
anchor2 = find_para('4. Discussion', exact=True)
anchor2.insert_paragraph_before('3.8 Connectivity Map reverse matching', style='Heading 2')
results_text = (
    'Three of the five perilla components could be matched to CMap perturbations with connectivity '
    'records: apigenin (two perturbation records, BRD-K01493881 and BRD-K12057390) and rosmarinic acid '
    '(one record, BRD-K20313525). Luteolin is registered in the CMap perturbation registry '
    '(BRD-K05236810) but has no connectivity record in the current Touchstone build, and perilla '
    'aldehyde and perilla ketone are not represented in the CMap registry. All three matched records '
    'returned negative connectivity tau values (Table 4): apigenin returned tau of \u22127.87 '
    '(global rank 4,098 of 8,798; 46.6th percentile) and \u221280.94 (rank 7,694; 87.5th percentile), '
    'and rosmarinic acid returned tau of \u221233.82 (rank 5,345; 60.8th percentile). Thus, at the '
    'compound level, none of the matched perilla components exhibited a positive transcriptional '
    'connectivity profile resembling the 23-target query signature, and the reverse matching did not '
    'provide compound-level transcriptional support for the triple mapping. This null result is '
    'consistent with the context mismatch between the immortalized cell-line reference signatures '
    'underlying CMap and the in vivo ICH recovery transcriptome, as discussed below.')
anchor2.insert_paragraph_before(results_text)
anchor2.insert_paragraph_before('Table 4 Connectivity Map reverse matching of the perilla query signature')

# Table 3（先建在文末，再移动到 "4. Discussion" 之前）
tbl = d.add_table(rows=4, cols=5)
# 手动给所有单元格加边框（文档无 Table Grid 样式，与现有表格保持一致的朴素风格）
from docx.oxml.ns import qn
from docx.oxml import OxmlElement
for row in tbl.rows:
    for cell in row.cells:
        tcPr = cell._tc.get_or_add_tcPr()
        borders = OxmlElement('w:tcBorders')
        for edge in ('top', 'left', 'bottom', 'right'):
            el = OxmlElement('w:' + edge)
            el.set(qn('w:val'), 'single')
            el.set(qn('w:sz'), '4')
            el.set(qn('w:color'), '000000')
            borders.append(el)
        tcPr.append(borders)
data = [
    ['Component', 'CMap pert_id', 'tau', 'Global rank (of 8,798)', 'Percentile'],
    ['apigenin', 'BRD-K01493881', '-7.87', '4,098', '46.6%'],
    ['rosmarinic acid', 'BRD-K20313525', '-33.82', '5,345', '60.8%'],
    ['apigenin', 'BRD-K12057390', '-80.94', '7,694', '87.5%'],
]
for i, row in enumerate(data):
    for j, val in enumerate(row):
        tbl.cell(i, j).text = val
anchor2._p.addprevious(tbl._tbl)

# ---------- 3. Discussion: CMap 段（插在 "Positioning and limitations." 之前）----------
anchor3 = find_para('Positioning and limitations.')
disc_text = (
    'An orthogonal compound-level check was performed with the Connectivity Map. Although three of '
    'the five components could be matched to CMap perturbations, all matched records returned negative '
    'connectivity tau values, and luteolin lacked a connectivity record in the current build. This '
    'apparent discordance with the cell-type-resolved mapping does not, however, refute the triple '
    'mapping. CMap reference signatures are elicited in immortalized human cell lines under controlled '
    'compound-dose conditions, whereas the triple mapping describes the endogenous transcriptional '
    'architecture of the injured mouse brain across the recovery timeline; the context dependence of '
    'compound action means that a cell-type-specific engagement program in the disease tissue is not '
    'expected to reproduce as a bulk signature in unrelated cell lines. Moreover, reverse matching '
    'with a 23-gene query signature is intrinsically less specific than the full-transcriptome '
    'signatures on which CMap connectivity is optimized, and the mouse-to-human ortholog conversion '
    'further attenuates signal. The CMap result should therefore be read as a compound-level null '
    'finding that bounds the interpretation of the mapping and reinforces the need for direct '
    'experimental validation, rather than as evidence against the cell-type-specific engagement '
    'patterns it identifies.')
anchor3.insert_paragraph_before(disc_text)

# ---------- 4. Limitations：在 Finally 前插入 Fifth ----------
p_lim = anchor3
old_lim = ('Finally, the mapping is descriptive of the mouse recovery brain and requires '
           'validation in human ICH tissue before clinical translation.')
new_lim = ('Fifth, the compound-level orthogonal check based on the Connectivity Map returned '
           'negative connectivity tau for all matched perturbations, indicating that the '
           'immortalized cell-line reference context does not reproduce the in vivo mapping; this '
           'context mismatch, together with the limited specificity of a 23-gene reverse-matching '
           'signature, means that compound-level transcriptional support remains absent and must be '
           'sought in disease-relevant experimental models. Finally, the mapping is descriptive of the '
           'mouse recovery brain and requires validation in human ICH tissue before clinical '
           'translation.')
assert replace_in_runs(p_lim, old_lim, new_lim), 'limitations replacement failed'

# ---------- 5. 摘要：插入 CMap 句 ----------
p_abs = d.paragraphs[1]
old_abs = 'This cell-type-resolved triple mapping provides a testable cellular and regulatory blueprint'
new_abs = ('As an orthogonal compound-level check, a Connectivity Map reverse matching of the '
           '23-target query signature returned negative connectivity tau for all matched '
           'perturbations (apigenin and rosmarinic acid; luteolin, perilla aldehyde and perilla ketone '
           'had no connectivity records), indicating that the mapping evidence is context-specific '
           'and requires direct experimental validation. This cell-type-resolved triple mapping '
           'provides a testable cellular and regulatory blueprint')
assert replace_in_runs(p_abs, old_abs, new_abs), 'abstract replacement failed'

# ---------- 6. 结论：追加 CMap 句 ----------
p_concl = find_para('By integrating hdWGCNA')
old_c = ('with the mechanistic and translational focus appropriately placed on luteolin, '
         'rosmarinic acid, perilla aldehyde and apigenin.')
new_c = ('with the mechanistic and translational focus appropriately placed on luteolin, rosmarinic '
         'acid, perilla aldehyde and apigenin. An orthogonal Connectivity Map reverse matching '
         'returned negative connectivity for all matched perturbations, underscoring that the mapping '
         'is a context-specific, hypothesis-generating blueprint that requires direct experimental '
         'validation.')
assert replace_in_runs(p_concl, old_c, new_c), 'conclusion replacement failed'

# ---------- 7. 参考文献 [39]（文末追加）----------
d.add_paragraph(
    '[39] Corsello SM, Kuchinskas M, Singh SN, et al. The Connectivity Map: a user-friendly platform '
    'linking compound-induced gene-expression signatures to genes, pathways, and diseases. Nat '
    'Commun. 2020;11(1):4836. DOI: 10.1038/s41467-020-17556-3.')

d.save(DST)
print('V5 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
