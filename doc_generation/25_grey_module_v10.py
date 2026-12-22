# -*- coding: utf-8 -*-
"""V9 -> V10: hdWGCNA 灰色模块剔除确认。
标准 WGCNA 实践：grey 模块为未分配基因集（与所有模块无显著共表达），
在共表达解释与报告中剔除。剔除后：
- 有效共表达模块 12 -> 11；
- 8 个 target–module 链接中剔除 4 个指向 grey 的链接（Ptgs2×3、Mmp9×1），
  有效链接 4 个（Pparg–purple×2、Hmox1–blue×1、Cdkn1a–yellow×1）；
- 三重映射 93 -> 89（53 细胞型 + 4 模块 + 32 调控子）。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V9.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V10.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

def replace_para(p, new_text):
    p.clear()
    p.add_run(new_text)

# 1. 摘要：12 -> 11 modules
p_abs = find('Intracerebral hemorrhage (ICH) carries high mortality')
t = p_abs.text.replace('hdWGCNA identified 12 co-expression modules',
                      'hdWGCNA identified 11 co-expression modules')
replace_para(p_abs, t)

# 2. 方法 2.3：grey 模块剔除说明
p_23 = find('High-dimensional weighted gene co-expression network analysis (hdWGCNA)')
new_23 = ('High-dimensional weighted gene co-expression network analysis (hdWGCNA)[17], an extension of the WGCNA '
          'framework[18], was performed on the 2,000 genes retained for network construction. Modules were identified '
          'with the standard hdWGCNA pipeline, and module\u2013gene relationships were quantified by module eigengene-based '
          'connectivity (kME). Twelve modules were identified, including a grey module of 581 genes that collected genes '
          'with no significant co-expression relationship to any module; consistent with standard WGCNA practice, the '
          'grey module was excluded from downstream co-expression interpretation and reporting, leaving 11 co-expression '
          'modules with sizes ranging from 35 genes (greenyellow) to 308 genes (turquoise).')
replace_para(p_23, new_23)

# 3. 方法 2.4：grey 处理
p_24 = find('Only 5 of the 23 target genes were retained in the 2,000-gene hdWGCNA network')
new_24 = ('Only 5 of the 23 target genes were retained in the 2,000-gene hdWGCNA network and therefore carried a natively '
          'defined kME. To avoid discarding module-level evidence for the remaining 18 targets, a forced-assignment '
          'procedure was applied: the module eigengenes of the 11 non-grey modules were recomputed from the existing '
          '2,000-gene network (principal component 1 of each module, i.e., the module eigengene), and each of the 18 '
          'un-retained targets was assigned to the non-grey module whose eigengene showed the highest absolute '
          'correlation with the gene\u2019s expression profile (a pseudo-kME); targets whose highest correlation was with the '
          'grey module were treated as having no clear co-expression module assignment. This yields a complete module '
          'mapping for all 23 targets while explicitly distinguishing natively embedded genes (in-network, native kME) '
          'from forcedly assigned genes (pseudo-kME).')
replace_para(p_24, new_24)

# 4. 方法 2.8：93 -> 89, 8 -> 4
p_28 = find('The complete mapping comprises 93 association instances')
t = p_28.text.replace('93 association instances (53 component\u2013target\u2013cell-type, 8 target\u2013module and 32 target\u2013regulon)',
                      '89 association instances (53 component\u2013target\u2013cell-type, 4 target\u2013module and 32 target\u2013regulon)')
t = t.replace('these 93 instances encode a convergent information set', 'these 89 instances encode a convergent information set')
t = t.replace('rather than as an enumerative list of 93 associations', 'rather than as an enumerative list of 89 associations')
replace_para(p_28, t)

# 5. 结果 3.3：重写
p_33 = find('hdWGCNA construction on the 2,000 network genes yielded 12 co-expression modules')
new_33 = ('hdWGCNA construction on the 2,000 network genes yielded 11 co-expression modules after exclusion of the grey '
          'module (581 genes with no significant module membership), with sizes ranging from 35 genes (greenyellow) to '
          '308 genes (turquoise) (Table 1). Five of the 23 target genes were retained in the 2,000-gene network and were '
          'examined for native module connectivity (Figure 5): Hmox1 was tightly connected to the blue module '
          '(kME = 0.50), Cdkn1a to the yellow module (kME = 0.39) and Pparg to the purple module (kME = 0.26) and to the '
          'brown module (kME = 0.19), whereas Ptgs2 and Mmp9 showed negligible native module connectivity (highest '
          '|kME| \u2264 0.18 for Ptgs2 and \u2264 0.04 for Mmp9) and were assigned to the grey module, indicating no clear '
          'co-expression module membership. The remaining 18 targets were not retained in the 2,000-gene network; '
          'applying the forced-assignment procedure of section 2.4, each was assigned to the non-grey module whose '
          'eigengene correlated most strongly with its expression (pseudo-kME), extending module-level coverage to all '
          '23 targets and 7 of the 11 modules (blue, yellow, turquoise, magenta, purple, brown and green). The most '
          'prominent forced assignment was VEGFA to the turquoise module (pseudo-kME 0.274). The module-level '
          'associations were converted into 4 target\u2013module links in the triple mapping (Figure 6), the most prominent '
          'being the Hmox1\u2013blue and Cdkn1a\u2013yellow links, which position the Nrf2 effector and the cell-cycle inhibitor '
          'within defined co-expression programs.')
replace_para(p_33, new_33)

# 6. 结果 3.7：93 -> 89
p_37 = find('Combining the three layers, the analysis produced 93 association instances')
t = p_37.text.replace('the analysis produced 93 association instances',
                      'the analysis produced 89 association instances')
replace_para(p_37, t)

# 7. 结果 3.7 表注：93 -> 89, 8 -> 4
p_note = find('Note: Overview of the triple mapping: 53 component')
t = p_note.text.replace('53 component\u2013target\u2013cell-type, 8 target\u2013module and 32 target\u2013regulon association instances',
                        '53 component\u2013target\u2013cell-type, 4 target\u2013module and 32 target\u2013regulon association instances')
replace_para(p_note, t)

# 8. 结论：12 -> 11
p_conc = find('By integrating hdWGCNA, SCENIC and Slingshot analyses')
t = p_conc.text.replace('nine cell types, 12 co-expression modules and 72 regulons',
                        'nine cell types, 11 co-expression modules and 72 regulons')
replace_para(p_conc, t)

d.save(DST)
print('V10 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
