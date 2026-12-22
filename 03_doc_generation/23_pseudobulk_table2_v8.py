# -*- coding: utf-8 -*-
"""V7 -> V8: 置换检验改样本水平（pseudobulk 配对 t 检验），重算表 2。
回应审稿断点 2：单细胞层面置换检验的伪重复问题。
用 pseudobulk_effect_sizes.csv 的配对 t 检验效应量替换单细胞置换的富集倍数/P/FDR，
特别如实处理 Mtor（fold≈1.03，统计显著但效应量接近 1）。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V7.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V8.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def replace_para(p, new_text):
    p.clear()
    p.add_run(new_text)

# 1. 方法 2.9：单细胞置换 -> pseudobulk 样本层面配对检验
p_29 = find('To test whether each target gene was significantly enriched')
new_29 = ('To test whether each target gene was significantly enriched in its mapped cell type at the sample '
          'level rather than across pooled nuclei (which would be subject to pseudo-replication), we performed a '
          'pseudobulk paired analysis. For each target gene, nuclei within each sample were aggregated into a '
          'pseudobulk for the mapped cell type and, separately, for the remaining nuclei, and the two pseudobulk '
          'values were compared within sample. The sample-level log-normalized difference (mapped cell type minus '
          'remaining nuclei) was tested by a paired t-test across samples, and P values were corrected for multiple '
          'testing with the Benjamini\u2013Hochberg (BH) FDR procedure. The enrichment fold was computed as '
          '2^(mean difference). A target was considered cell-type-specific if its FDR-corrected P value was < 0.05; '
          'because large sample sizes can yield statistical significance for small effect sizes, enrichment folds '
          'are reported alongside P values and interpreted together.')
replace_para(p_29, new_29)

# 2. 结果 3.2 段：重写统计检验结果
p_45 = find('To determine whether these cell-type preferences')
new_45 = ('To determine whether these cell-type preferences were statistically supported rather than merely '
          'descriptive, we applied the pseudobulk sample-level paired test described in section 2.9 (mapped cell '
          'type versus remaining nuclei within each sample, paired by sample; BH-FDR correction). Twenty-two of the '
          '23 targets showed statistically significant enrichment in their mapped cell type at FDR < 0.05 (Table 2); '
          'the exception was Mmp9 in smooth muscle/pericyte (fold 1.00, P = 0.677, n = 9 samples), for which the '
          'limited number of samples precluded a stable estimate. The strongest specificities were Cdkn1a in '
          'endothelial cells (fold 3.45), Gpx1 in endothelial cells (1.83) and Sod1 in smooth muscle/pericyte (1.61). '
          'Notably, Mtor in inhibitory neurons reached statistical significance (fold 1.03, P < 0.001) but with an '
          'enrichment fold close to 1, indicating a small effect that should not be over-interpreted as strong '
          'cell-type specificity. Overall, the pseudobulk sample-level test quantitatively supports the cell-type-'
          'resolved mapping while disclosing the effect-size range of the individual associations.')
replace_para(p_45, new_45)

# 3. 表 2 表题
p_t2cap = find('Table 2 Cell-type mapping and permutation-test statistics')
replace_para(p_t2cap, 'Table 2 Cell-type mapping and pseudobulk sample-level statistics of the 23 perilla target genes')

# 4. 表 2 表注
p_t2note = find('Note: Association score is the log-normalized mean expression in the mapped')
new_note = ('Note: Association score is the log-normalized mean expression in the mapped (highest-expressing) cell '
            'type. Enrichment fold is 2^(mean sample-level log-normalized difference) between the mapped cell type '
            'and the remaining nuclei within each sample (paired t-test). P values and FDR are from the pseudobulk '
            'paired t-test with Benjamini\u2013Hochberg correction. Enrichment folds close to 1 indicate small effect '
            'sizes even when statistically significant.')
replace_para(p_t2note, new_note)

# 5. 表 2 替换 fold/P/FDR
new_data = {
 'Nfkb1': ('1.29','<0.001','<0.001'),
 'Trp53': ('1.04','0.0017','0.0019'),
 'Bax': ('1.04','0.0010','0.0012'),
 'Bcl2': ('1.12','<0.001','<0.001'),
 'Casp3': ('1.02','0.0400','0.0418'),
 'Casp8': ('1.16','<0.001','<0.001'),
 'Mapk1': ('1.13','<0.001','<0.001'),
 'Mapk8': ('1.14','<0.001','<0.001'),
 'Mapk14': ('1.14','<0.001','<0.001'),
 'Pparg': ('1.08','<0.001','<0.001'),
 'Ptgs2': ('1.06','<0.001','<0.001'),
 'Sod1': ('1.61','0.0012','0.0014'),
 'Sod2': ('1.06','<0.001','<0.001'),
 'Cat': ('1.16','<0.001','<0.001'),
 'Gpx1': ('1.83','<0.001','<0.001'),
 'Nqo1': ('1.03','<0.001','<0.001'),
 'Hmox1': ('1.23','<0.001','<0.001'),
 'Hif1a': ('1.11','<0.001','<0.001'),
 'Vegfa': ('1.30','<0.001','<0.001'),
 'Akt1': ('1.25','<0.001','<0.001'),
 'Mtor': ('1.03','<0.001','<0.001'),
 'Cdkn1a': ('3.45','<0.001','<0.001'),
 'Mmp9': ('1.00','0.6772','0.6772'),
}
tbl = [t for t in d.tables if t.rows[0].cells[0].text.strip()=='Target gene'][0]
for r in tbl.rows[1:]:
    g = r.cells[0].text.strip()
    if g in new_data:
        fold, p, fdr = new_data[g]
        r.cells[3].text = fold
        r.cells[4].text = p
        r.cells[5].text = fdr

d.save(DST)
print('V8 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
