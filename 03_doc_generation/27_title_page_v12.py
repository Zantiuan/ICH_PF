# -*- coding: utf-8 -*-
"""V11 -> V12: 方法 2.8 中 12 hdWGCNA modules 残留修正 + 题名页核对与补充。
- 修正 [27] '12 hdWGCNA modules' -> '11'（grey 剔除后）；
- 文档原无题名页（无标题/作者/单位），补充题名页框架，作者与单位以占位符标注。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document
from docx.oxml import OxmlElement
from docx.text.paragraph import Paragraph
from docx.enum.text import WD_ALIGN_PARAGRAPH

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V11.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V12.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

# 1. 修正 [27] 方法 2.8：12 -> 11（run 级替换，保留格式）
p_27 = find('(ii) Gene-to-module score: the kME between the gene and each of the 12 hdWGCNA modules')
for r in p_27.runs:
    if '12 hdWGCNA modules' in r.text:
        r.text = r.text.replace('12 hdWGCNA modules', '11 hdWGCNA modules')

# 2. 题名页：在 Abstract 之前插入标题、作者/单位占位符
p_abs = find('Abstract')

def insert_before(p, text, bold=False, center=False):
    new_p = OxmlElement('w:p')
    p._p.addprevious(new_p)
    np = Paragraph(new_p, p._parent)
    if center:
        np.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = np.add_run(text)
    if bold:
        run.bold = True
    return np

title = ('Cell-type, Module and Regulatory Triple Mapping of Perilla frutescens Active Components '
         'in the Recovery Phase After Intracerebral Hemorrhage')
insert_before(p_abs, title, bold=True, center=True)
insert_before(p_abs, '')
insert_before(p_abs, '[Author names \u2014 please fill in]', center=True)
insert_before(p_abs, '[Affiliations \u2014 please fill in]', center=True)
insert_before(p_abs, '[Corresponding author \u2014 please fill in]', center=True)
insert_before(p_abs, '')

d.save(DST)
print('V12 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
