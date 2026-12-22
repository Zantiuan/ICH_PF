# -*- coding: utf-8 -*-
"""V10 -> V11: 图题完整性核对与修正。
- 补充 Figure 3 图题（正文引用但缺失图注）；
- 修正 [57] 中 grey 剔除后残留的 '12 hdWGCNA modules' -> '11'。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V10.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V11.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def insert_after(p, text):
    new_p = OxmlElement('w:p')
    p._p.addnext(new_p)
    np = Paragraph(new_p, p._parent)
    np.add_run(text)
    return np

# 1. 补充 Figure 3 图题：插入到结果 3.2 正文（含 Figure 3 引用）之后
p_32 = find('The log-normalized mean expression of the 23 target genes was computed for each of the nine cell types')
fig3 = ('Figure 3 Cell-type-specific expression of the 23 perilla target genes across the nine cell types. The '
        'log-normalized mean expression of each target gene is shown for all nuclei assigned to each cell type, '
        'revealing pronounced cell-type specificity of the mapped targets.')
insert_after(p_32, fig3)

# 2. 修正 [57] 图注中 12 -> 11（run 级替换，保留格式）
p_57 = find('Note: kME (module eigengene-based connectivity) of the target genes against each of the 12 hdWGCNA modules')
for r in p_57.runs:
    if '12 hdWGCNA modules' in r.text:
        r.text = r.text.replace('12 hdWGCNA modules', '11 hdWGCNA modules')

d.save(DST)
print('V11 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
