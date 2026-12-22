# -*- coding: utf-8 -*-
"""V13 -> V14: 投稿前五项必做
① fold 底数修正：方法 2.9 fold = 2^(mean difference) -> exp(mean difference)；表 2 fold 用 exp 底数重算
② 技术重复取均值：72 样本 = 24 生物学单位 × 3 技术重复，方法 2.9 写明，表 2 P/FDR 用新检验结果
③ 效应量门槛重述：≥1.5 强 / 1.2–1.5 中 / <1.2 弱；3.2 首句、Casp3 表述、摘要按门槛分层
④ 表 1：12 modules -> 11、93 association instances -> 89；Figure 2 题注改为真正图题
⑤ 换 [13]：删除 Jiang 2026 (Seurat v6)，Stuart 2019 -> [13]、Hao 2021 -> [14]，
   正文引用 [13,14,15] -> [13,14]，后续引用 ≥14 全部减 1；
   数据可得性表述调整；hdWGCNA 参数补充（soft power 6、minModuleSize 30、mergeCutHeight 0.25）
"""
import io, sys, re
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V13.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V14.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def replace_in_paragraph(p, old, new):
    t = p.text
    if old not in t:
        raise ValueError('old text not found in paragraph: ' + old[:60])
    p.clear()
    p.add_run(t.replace(old, new, 1))

# ============================================================
# ③-a 摘要：按效应量门槛分层重述
# ============================================================
p_abs = find('Intracerebral hemorrhage (ICH) carries high mortality')
old_abs = ('Cell-type specificity was quantified by a pseudobulk sample-level paired analysis '
           '(paired t-test within sample; BH-FDR): 22 of the 23 targets showed significant '
           'cell-type enrichment (fold 1.00–3.45; the exception was Mmp9 in smooth muscle/pericyte, '
           'n = 9 samples).')
new_abs = ('Cell-type specificity was quantified by a pseudobulk sample-level paired analysis across '
           '24 independent biological units (technical replicates averaged; paired t-test; BH-FDR): '
           '22 of the 23 targets showed significant cell-type enrichment (fold 1.00–5.52; the exception '
           'was Mmp9 in smooth muscle/pericyte), but effect sizes were graded: 3 targets showed strong '
           'enrichment (fold ≥ 1.5), 8 moderate (fold 1.2–1.5) and 11 weak (fold < 1.2), indicating that '
           'the statistical significance was driven by the high power of the paired design rather than '
           'uniformly large between-cell-type differences.')
replace_in_paragraph(p_abs, old_abs, new_abs)
print('[1] 摘要按效应量门槛重述完成')

# ============================================================
# ⑤-a [19] Seurat 框架引用：[13,14,15] -> 占位，待全局重编号后恢复
# ============================================================
p19 = find('Nuclei were filtered on mitochondrial gene ratio')
replace_in_paragraph(p19, 'Seurat framework[13,14,15]', 'Seurat framework[13,##]')
print('[2] [19] 引用占位完成')

# ============================================================
# ⑤-b 方法 2.3 hdWGCNA 参数补充
# ============================================================
p21 = find('High-dimensional weighted gene co-expression network analysis (hdWGCNA)')
replace_in_paragraph(p21,
    'Modules were identified with the standard hdWGCNA pipeline, and module–gene relationships',
    'Modules were identified with the standard hdWGCNA pipeline (signed network, soft power 6 '
    'selected by the TestSoftPowers evaluation, minimum module size of 30 genes and module merge '
    'height of 0.25), and module–gene relationships')
print('[3] hdWGCNA 参数补充完成')

# ============================================================
# ①② 方法 2.9：技术重复取均值 + exp 底数 + 效应量门槛
# ============================================================
p40 = find('To test whether each target gene was significantly enriched in its mapped cell type')
new_40 = (
    'To test whether each target gene was significantly enriched in its mapped cell type at the '
    'sample level rather than across pooled nuclei (which would be subject to pseudo-replication), '
    'we performed a pseudobulk paired analysis. The 72 sequenced samples comprise 24 independent '
    'biological units (6 time points × 2 mice × 2 brain regions), each sequenced as three technical '
    'replicates (three separate library preparations from the same nucleus suspension); the three '
    'technical replicates of each biological unit were first averaged, so that all paired tests were '
    'performed across the 24 independent biological units rather than across the 72 sequenced '
    'samples, eliminating residual pseudo-replication. For each target gene, nuclei within each '
    'averaged sample were aggregated into a pseudobulk for the mapped cell type and, separately, for '
    'the remaining nuclei, and the two pseudobulk values were compared within sample. The '
    'sample-level log-normalized difference (mapped cell type minus remaining nuclei) was tested by a '
    'paired t-test across biological units, and P values were corrected for multiple testing with '
    'the Benjamini–Hochberg (BH) FDR procedure. The enrichment fold was computed as '
    'exp(mean difference), because Seurat log-normalization applies the natural logarithm. A target '
    'was considered cell-type-specific if its FDR-corrected P value was < 0.05; because the paired '
    'design is statistically powerful, statistical significance alone does not imply a large effect, '
    'and enrichment folds are therefore reported alongside P values and interpreted together within '
    'pre-defined effect-size tiers (fold ≥ 1.5 strong, 1.2–1.5 moderate, < 1.2 weak).'
)
p40.clear()
p40.add_run(new_40)
print('[4] 方法 2.9 技术重复取均值 + exp 底数完成')

# ============================================================
# ④ Figure 2 题注
# ============================================================
p49 = find('Figure 2 Nuclei counts were computed from the cell-type annotation')
new_49 = (
    'Figure 2 Composition of the integrated CNP0006428 snRNA-seq atlas. After quality control and '
    'Harmony-based integration of the 72 samples, the 144,724 nuclei were annotated into nine cell '
    'types; the bars show the number of nuclei assigned to each cell type, illustrating the mixed '
    'neuronal, glial and vascular composition of the peri-hematomal tissue and providing the cellular '
    'framework for the triple mapping.'
)
p49.clear()
p49.add_run(new_49)
print('[5] Figure 2 题注改写完成')

# ============================================================
# ③-b 3.2 首句与 Casp3 表述
# ============================================================
p51 = find('The log-normalized mean expression of the 23 target genes was computed for each of the nine cell types')
replace_in_paragraph(p51,
    'revealing pronounced cell-type specificity (Figure 3).',
    'revealing a consistent but effect-size-graded pattern of cell-type-biased expression (Figure 3).')
replace_in_paragraph(p51,
    'and Mapk14, Bax, Trp53 and Casp3 were most readily detected in microglia relative to the other populations.',
    'and Mapk14, Bax and Trp53 were most readily detected in microglia relative to the other '
    'populations, whereas Casp3 was expressed at comparable, low levels across all nine cell types '
    '(a descriptive microglial peak not accompanied by a measurable enrichment difference; see below).')
print('[6] 3.2 首句与 Casp3 表述修正完成')

# ============================================================
# ③-c 3.2 统计段按效应量门槛重写
# ============================================================
p53 = find('To determine whether these cell-type preferences were statistically supported')
new_53 = (
    'To determine whether these cell-type preferences were statistically supported rather than '
    'merely descriptive, we applied the pseudobulk sample-level paired test described in section 2.9 '
    '(mapped cell type versus remaining nuclei within each biological unit, paired by sample; '
    'BH-FDR correction). Twenty-two of the 23 targets showed statistically significant enrichment '
    'in their mapped cell type at FDR < 0.05 (Table 2); the exception was Mmp9 in smooth '
    'muscle/pericyte (fold 1.00, P = 0.546, n = 11 biological units), for which the limited number of '
    'samples precluded a stable estimate. To avoid over-interpreting statistical significance as '
    'strong cell-type specificity, we interpreted the significant associations within pre-defined '
    'effect-size tiers. Three targets showed strong enrichment (fold ≥ 1.5): Cdkn1a in endothelial '
    'cells (fold 5.52), Gpx1 in endothelial cells (2.44) and Sod1 in smooth muscle/pericyte (2.11). '
    'Eight targets showed moderate enrichment (fold 1.2–1.5): Vegfa in astrocytes (1.46), Nfkb1 in '
    'microglia (1.39), Akt1 in endothelial cells (1.33), Casp8 in microglia (1.23), Hmox1 in '
    'microglia (1.22), Cat in endothelial cells (1.21), Mapk8 in neurons (1.21) and Mapk1 in neurons '
    '(1.20). The remaining 11 significant targets showed weak enrichment (fold < 1.2, range '
    '1.04–1.19); their statistical significance reflects the high power of the paired design across '
    '24 biological units rather than a large between-cell-type difference, and they represent '
    'consistent but small-magnitude cell-type preferences. Notably, Mtor in inhibitory neurons '
    'reached statistical significance (fold 1.05, P = 0.0025) with an enrichment fold close to 1, a '
    'small effect that should not be over-interpreted as strong cell-type specificity. Overall, the '
    'pseudobulk sample-level test quantitatively supports the cell-type-resolved mapping, while the '
    'effect-size tiers disclose that only a subset of the associations represent strong, '
    'cell-type-specific enrichment.'
)
p53.clear()
p53.add_run(new_53)
print('[7] 3.2 统计段按效应量门槛重写完成')

# ============================================================
# ① 表 2 表注：exp 底数 + 生物学单位
# ============================================================
p59 = find('Note: Association score is the log-normalized mean expression in the mapped')
replace_in_paragraph(p59,
    'Enrichment fold is 2^(mean sample-level log-normalized difference) between the mapped cell type '
    'and the remaining nuclei within each sample (paired t-test). P values and FDR are from the '
    'pseudobulk paired t-test with Benjamini–Hochberg correction.',
    'Enrichment fold is exp(mean sample-level log-normalized difference) between the mapped cell '
    'type and the remaining nuclei within each biological unit (Seurat log-normalization applies the '
    'natural logarithm; paired t-test). P values and FDR are from the pseudobulk paired t-test across '
    'the 24 independent biological units (technical replicates averaged) with '
    'Benjamini–Hochberg correction.')
print('[8] 表 2 表注修正完成')

# ============================================================
# ⑤-c 数据可得性表述调整
# ============================================================
p98 = find('The snRNA-seq dataset analyzed in this study is publicly available')
replace_in_paragraph(p98,
    'The processed analysis objects generated in the present study (integrated Seurat objects, '
    'hdWGCNA networks, SCENIC regulons, Slingshot trajectories and triple-mapping results) are '
    'available from the corresponding author upon reasonable request.',
    'The processed analysis objects generated in the present study (integrated Seurat objects, '
    'hdWGCNA networks, SCENIC regulons, Slingshot trajectories and triple-mapping results) are '
    'available from the corresponding author upon reasonable request; all analyses were performed '
    'with publicly available software on the publicly available CNGB record, so that the reported '
    'results can be reproduced from the public data.')
print('[9] 数据可得性表述调整完成')

def set_cell_text(cell, text):
    # 保留第一个段落，清空其余段落；清空首个段落的 run 后写入新文本
    for para in cell.paragraphs[1:]:
        para._p.getparent().remove(para._p)
    p0 = cell.paragraphs[0]
    for run in p0.runs:
        run.text = ''
    p0.add_run(text)

# ============================================================
# ④ 表 1：12 -> 11、93 -> 89
# ============================================================
t1 = d.tables[0]
for r in t1.rows:
    c0, c1 = r.cells[0].text.strip(), r.cells[1].text.strip()
    if c0 == 'hdWGCNA modules':
        assert c1 == '12 (2,000 genes)', c1
        set_cell_text(r.cells[1], '11 (2,000 genes)')
    if c0 == 'Triple mapping':
        assert '93 association instances' in c1, c1
        set_cell_text(r.cells[1], c1.replace('93 association instances', '89 association instances'))
print('[10] 表 1 修正完成（11 modules、89 association instances）')

# ============================================================
# ①② 表 2：fold（exp 底数）/P/FDR 重算（技术重复取均值后）
# ============================================================
new_table2 = {
    'Nfkb1':    ('1.39', '<0.001', '<0.001'),
    'Trp53':    ('1.06', '0.0032', '0.0046'),
    'Bax':      ('1.04', '0.0098', '0.0125'),
    'Bcl2':     ('1.19', '<0.001', '<0.001'),
    'Casp3':    ('1.04', '0.0303', '0.0317'),
    'Casp8':    ('1.23', '<0.001', '<0.001'),
    'Mapk1':    ('1.20', '<0.001', '<0.001'),
    'Mapk8':    ('1.21', '<0.001', '<0.001'),
    'Mapk14':   ('1.09', '0.0201', '0.0220'),
    'Pparg':    ('1.11', '<0.001', '<0.001'),
    'Ptgs2':    ('1.07', '0.0146', '0.0168'),
    'Sod1':     ('2.11', '<0.001', '<0.001'),
    'Sod2':     ('1.08', '0.0056', '0.0075'),
    'Cat':      ('1.21', '<0.001', '<0.001'),
    'Gpx1':     ('2.44', '<0.001', '<0.001'),
    'Nqo1':     ('1.04', '<0.001', '<0.001'),
    'Hmox1':    ('1.22', '0.0028', '0.0043'),
    'Hif1a':    ('1.10', '0.0111', '0.0135'),
    'Vegfa':    ('1.46', '<0.001', '<0.001'),
    'Akt1':     ('1.33', '<0.001', '<0.001'),
    'Mtor':     ('1.05', '0.0025', '0.0042'),
    'Cdkn1a':   ('5.52', '<0.001', '<0.001'),
    'Mmp9':     ('1.00', '0.5460', '0.5460'),
}
t2 = d.tables[1]
for r in t2.rows[1:]:
    gene = r.cells[0].text.strip()
    if gene not in new_table2:
        raise ValueError('表 2 出现未预期基因: ' + gene)
    fold, pv, fdr = new_table2[gene]
    set_cell_text(r.cells[3], fold)
    set_cell_text(r.cells[4], pv)
    set_cell_text(r.cells[5], fdr)
print('[11] 表 2 fold/P/FDR 重算完成（23 个靶点）')

# ============================================================
# ⑤-d 删除 [13] Jiang 2026 条目 + 引用重编号
# ============================================================
# 删除 [13] 条目段落
p_del = None
for p in d.paragraphs:
    if p.text.strip().startswith('[13] Jiang L'):
        p_del = p
        break
assert p_del is not None, '[13] 条目未找到'
p_del._p.getparent().remove(p_del._p)
print('[12] 删除 [13] Jiang 2026 条目完成')

def shift_ref(text):
    """引用编号：≥14 减 1（13 保留）。"""
    def repl(m):
        inner = m.group(1)
        new_inner = re.sub(r'\d+',
            lambda n: str(int(n.group(0)) - 1) if int(n.group(0)) >= 14 else n.group(0),
            inner)
        return '[' + new_inner + ']'
    return re.sub(r'\[([\d\s,–\-]+)\]', repl, text)

shifted = 0
for p in d.paragraphs:
    t = p.text
    if not t.strip():
        continue
    if re.search(r'\[\d[\d\s,–\-]*\]', t):
        # 仅处理引用型方括号：正文与参考文献编号
        new_t = shift_ref(t)
        if new_t != t:
            p.clear()
            p.add_run(new_t)
            shifted += 1
print('[13] 引用重编号完成，影响段落数:', shifted)

# ============================================================
# 恢复 [19] 的占位引用：[13,##] -> [13,14]
# ============================================================
p19b = find('Nuclei were filtered on mitochondrial gene ratio')
replace_in_paragraph(p19b, 'Seurat framework[13,##]', 'Seurat framework[13,14]')
print('[14] [19] 引用恢复为 [13,14]（Stuart 2019 + Hao 2021）')

d.save(DST)
print('\nV14 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
