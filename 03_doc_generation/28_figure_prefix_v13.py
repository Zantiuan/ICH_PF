# -*- coding: utf-8 -*-
"""V12 -> V13: 图题前缀统一与去重。
- 删除补充的 Figure 3 图题（与原文 [49] 图注重复）；
- 将原文以 'Note:' 开头的图注统一改为 'Figure X' 前缀（表注保留 Note）；
- 图注编号：[43]→Figure 2、[49]→Figure 3、[51]→Figure 4、[57]→Figure 5、
  [59]→Figure 6、[65]→Figure 7、[67]→Figure 8、[73]→Figure 9、[77]→Figure 10。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V12.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V13.docx'

d = Document(SRC)

def find(prefix):
    for p in d.paragraphs:
        if p.text.strip().startswith(prefix):
            return p
    raise ValueError('not found: ' + prefix)

# 1. 删除补充的 Figure 3 图题（与 [49] 重复）
p_fig3 = find('Figure 3 Cell-type-specific expression of the 23 perilla target genes')
p_fig3._p.getparent().remove(p_fig3._p)

# 2. 图注前缀统一：Note -> Figure X
def set_caption(prefix, fig_no, new_head):
    p = find(prefix)
    t = p.text.replace('Note: ', new_head + ' ', 1)
    p.clear()
    p.add_run(t)

# [43] -> Figure 2
set_caption('Note: Nuclei counts were computed from the cell-type annotation',
            2, 'Figure 2')
# [49] -> Figure 3（内容补全）
p49 = find('Note: Mean expression of the 23 target genes in each of the nine cell types')
t49 = ('Figure 3 Cell-type-specific expression of the 23 perilla target genes across the nine cell types. '
       'Mean expression was computed over all nuclei assigned to each cell type (144,724 nuclei in total).')
p49.clear(); p49.add_run(t49)
# [51] -> Figure 4
set_caption('Note: Dot plot of target expression across the nine cell types',
            4, 'Figure 4')
# [57] -> Figure 5
set_caption('Note: kME (module eigengene-based connectivity) of the target genes',
            5, 'Figure 5')
# [59] -> Figure 6
set_caption('Note: Module-level associations (kME and forced pseudo-kME)',
            6, 'Figure 6')
# [65] -> Figure 7
set_caption('Note: Skeleton plot of the 10 Slingshot lineages',
            7, 'Figure 7')
# [67] -> Figure 8
set_caption('Note: UMAP colored by Slingshot pseudotime',
            8, 'Figure 8')
# [73] -> Figure 9
set_caption('Note: Mean expression of the 23 target genes grouped by functional category',
            9, 'Figure 9')
# [77] -> Figure 10
set_caption('Note: Overview of the triple mapping',
            10, 'Figure 10')

d.save(DST)
print('V13 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
