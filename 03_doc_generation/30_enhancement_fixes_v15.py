# -*- coding: utf-8 -*-
"""V14 -> V15: 增强项中能直接改的部分
① 题名：改为用户建议版（含 mouse、regulon、recovering brain）
② 3.3 强制指派矛盾：删除强制指派（pseudo-kME），只报原生 kME
   —— 方法 2.4、方法 2.8(ii)、结果 3.3、Figure 6 图注、局限性第三点
③ 2.8(iii) NES 概念错位：motif NES（motif 层面分数）改为 regulon membership + AUCell 活性
   —— 方法 2.8(iii)、摘要
④ 方法 2.9 补充 MIN_N=10 过滤描述（核对中发现的方法透明度缺口）
"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V14.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V15.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def replace_in_paragraph(p, old, new):
    t = p.text
    if old not in t:
        raise ValueError('old text not found: ' + old[:60])
    p.clear()
    p.add_run(t.replace(old, new, 1))

# ============================================================
# ① 题名
# ============================================================
p_title = find('Cell-type, Module and Regulatory Triple Mapping')
p_title.clear()
p_title.add_run('Cell-type-, module- and regulon-resolved mapping of Perilla frutescens '
                'targets in the recovering mouse brain after intracerebral haemorrhage')
print('[1] 题名已改为建议版')

# ============================================================
# ③ 摘要：NES -> regulon membership
# ============================================================
p_abs = find('Intracerebral hemorrhage (ICH) carries high mortality')
replace_in_paragraph(p_abs,
    'gene-to-regulon as SCENIC motif NES.',
    'gene-to-regulon by regulon membership (SCENIC).')
print('[2] 摘要 NES 表述修正完成')

# ============================================================
# ② 方法 2.4：删除强制指派，整段重写
# ============================================================
p23 = find('Only 5 of the 23 target genes were retained in the 2,000-gene hdWGCNA network')
new_23 = (
    'Only 5 of the 23 target genes were retained in the 2,000-gene hdWGCNA network and '
    'therefore carried a natively defined kME, and only these genes were eligible for '
    'module-level mapping. The remaining 18 targets were not members of the network gene set '
    'and therefore have no module-level association; this is reported explicitly rather than '
    'compensated by an assignment procedure, so that module-level evidence is reported only '
    'where the network actually supports it.'
)
p23.clear()
p23.add_run(new_23)
print('[3] 方法 2.4 删除强制指派完成')

# ============================================================
# ② 方法 2.8 (ii)：删除 pseudo-kME
# ============================================================
p33 = find('(ii) Gene-to-module score:')
replace_in_paragraph(p33,
    '; for the 18 un-retained targets this is the pseudo-kME defined in section 2.4.',
    '; targets not retained in the 2,000-gene network (section 2.4) have no module-level '
    'association and are not assigned to any module.')
print('[4] 方法 2.8(ii) 修正完成')

# ============================================================
# ③ 方法 2.8 (iii)：NES 概念错位修正
# ============================================================
p34 = find('(iii) Gene-to-regulon score:')
new_34 = (
    '(iii) Gene-to-regulon association: defined by regulon membership, i.e., a target gene is '
    'linked to every SCENIC regulon whose transcription-factor-to-target gene set contains it; '
    'among these, the mapped regulon is the one with the highest AUCell activity score in the '
    'cell type where the gene is mapped.'
)
p34.clear()
p34.add_run(new_34)
print('[5] 方法 2.8(iii) NES 概念错位修正完成')

# ============================================================
# ④ 方法 2.9：补充 MIN_N=10 过滤描述
# ============================================================
p40 = find('To test whether each target gene was significantly enriched in its mapped cell type')
replace_in_paragraph(p40,
    'For each target gene, nuclei within each averaged sample were aggregated into a pseudobulk '
    'for the mapped cell type',
    'Biological units containing fewer than 10 nuclei of the mapped cell type were excluded '
    'from the paired test for that gene, because the mean expression of the mapped cell type '
    'in such units would be estimated too unstably. For each target gene, nuclei within each '
    'averaged sample were aggregated into a pseudobulk for the mapped cell type')
print('[6] 方法 2.9 补充 MIN_N 过滤描述完成')

# ============================================================
# ② 结果 3.3：重写（删强制指派，只报原生 kME）
# ============================================================
p61 = find('hdWGCNA construction on the 2,000 network genes yielded 11 co-expression modules')
new_61 = (
    'hdWGCNA construction on the 2,000 network genes yielded 11 co-expression modules after '
    'exclusion of the grey module (581 genes with no significant module membership), with sizes '
    'ranging from 35 genes (greenyellow) to 308 genes (turquoise) (Table 1). Of the 23 target '
    'genes, only 5 were retained in the 2,000-gene network and were therefore eligible for '
    'module-level mapping (Figure 5): Hmox1 was tightly connected to the blue module (kME = 0.50), '
    'Cdkn1a to the yellow module (kME = 0.39) and Pparg to the purple module (kME = 0.26) and to '
    'the brown module (kME = 0.19), whereas Ptgs2 and Mmp9 showed negligible native module '
    'connectivity (highest |kME| ≤ 0.18 for Ptgs2 and ≤ 0.04 for Mmp9) and were assigned to the '
    'grey module, indicating no clear co-expression module membership. The remaining 18 targets '
    'were not retained in the network gene set and therefore carry no module-level association; '
    'no assignment procedure was applied, so module-level evidence is reported only where the '
    'network supports it. These native module connectivities yielded 4 target–module links in the '
    'triple mapping (Figure 6), the most prominent being the Hmox1–blue and Cdkn1a–yellow links, '
    'which position the Nrf2 effector and the cell-cycle inhibitor within defined co-expression '
    'programs.'
)
p61.clear()
p61.add_run(new_61)
print('[7] 结果 3.3 重写完成')

# ============================================================
# ② Figure 6 图注
# ============================================================
p65 = find('Figure 6 Module-level associations (kME and forced pseudo-kME)')
new_65 = (
    'Figure 6 Module-level associations (native kME) of the target genes retained in the '
    'hdWGCNA network.'
)
p65.clear()
p65.add_run(new_65)
print('[8] Figure 6 图注修正完成')

# ============================================================
# ② 局限性第三点：强制指派表述改写
# ============================================================
p94 = find('Positioning and limitations.')
replace_in_paragraph(p94,
    'Third, 18 of the 23 target genes were not retained in the 2,000-gene hdWGCNA network, so '
    'module-level evidence for those genes relies on forced pseudo-kME assignment rather than '
    'native network membership; expanding the network gene set would strengthen module '
    'assignments.',
    'Third, 18 of the 23 target genes were not retained in the 2,000-gene hdWGCNA network and '
    'therefore carry no module-level evidence; expanding the network gene set would extend '
    'module-level coverage to more targets.')
print('[9] 局限性第三点修正完成')

d.save(DST)
print('\nV15 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
