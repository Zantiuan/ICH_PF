# -*- coding: utf-8 -*-
"""V5 -> V6: 删除 CMap 反向匹配章节（复审建议：优先删，回到靶点可及性图谱定位）
同时修正 [27] 刊名（Metabolic Brain Disease）。"""
import io, sys
sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

SRC = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V5.docx'
DST = 'C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V6.docx'

d = Document(SRC)

def drop_para(p):
    p._element.getparent().remove(p._element)

def drop_table(t):
    t._element.getparent().remove(t._element)

def para_list():
    return list(d.paragraphs)

def find_idx(prefix, exact=False):
    for i, p in enumerate(para_list()):
        t = p.text.strip()
        if (exact and t == prefix) or (not exact and t.startswith(prefix)):
            return i
    raise ValueError('not found: ' + prefix)

def replace_in_runs(para, old, new):
    for r in para.runs:
        if old in r.text:
            r.text = r.text.replace(old, new)
            return True
    return False

# ---------- 1. 删除方法 2.10（标题+正文，位于 "3. Results" 前）----------
i = find_idx('2.10 Connectivity Map reverse matching')
ps = para_list()
h_210 = ps[i]
b_210 = ps[i + 1]  # 紧随其后的方法正文
assert b_210.text.strip().startswith('To provide an orthogonal, compound-level'), b_210.text[:40]
drop_para(h_210)
drop_para(b_210)

# ---------- 2. 删除结果 3.8 + Table 4（标题+正文+表题+表格，位于 "4. Discussion" 前）----------
ps = para_list()
i = find_idx('3.8 Connectivity Map reverse matching')
h_38 = ps[i]
b_38 = ps[i + 1]      # 3.8 正文
t4_cap = ps[i + 2]    # Table 4 表题
assert b_38.text.strip().startswith('Three of the five perilla components'), b_38.text[:40]
assert t4_cap.text.strip().startswith('Table 4 Connectivity Map'), t4_cap.text[:40]
drop_para(h_38)
drop_para(b_38)
drop_para(t4_cap)
# 删除 Table 4（CMap 表；其余表格保留）
tbl_cmap = None
for t in d.tables:
    if t.rows[0].cells[0].text.strip() == 'Component':
        tbl_cmap = t
        break
assert tbl_cmap is not None, 'CMap table not found'
drop_table(tbl_cmap)

# ---------- 3. 删除讨论中 CMap 段（"An orthogonal compound-level check..."）----------
i = find_idx('An orthogonal compound-level check was performed')
p_disc = para_list()[i]
drop_para(p_disc)

# ---------- 4. 摘要：删除 CMap 句，恢复原文 ----------
p_abs = para_list()[1]
old_abs_v5 = ('As an orthogonal compound-level check, a Connectivity Map reverse matching of the '
              '23-target query signature returned negative connectivity tau for all matched '
              'perturbations (apigenin and rosmarinic acid; luteolin, perilla aldehyde and perilla '
              'ketone had no connectivity records), indicating that the mapping evidence is '
              'context-specific and requires direct experimental validation. This cell-type-resolved '
              'triple mapping provides a testable cellular and regulatory blueprint')
new_abs = 'This cell-type-resolved triple mapping provides a testable cellular and regulatory blueprint'
assert replace_in_runs(p_abs, old_abs_v5, new_abs), 'abstract revert failed'

# ---------- 5. 结论：删除 CMap 句，恢复原文 ----------
i = find_idx('By integrating hdWGCNA')
p_concl = para_list()[i]
old_concl_v5 = ('with the mechanistic and translational focus appropriately placed on luteolin, rosmarinic '
                'acid, perilla aldehyde and apigenin. An orthogonal Connectivity Map reverse matching '
                'returned negative connectivity for all matched perturbations, underscoring that the mapping '
                'is a context-specific, hypothesis-generating blueprint that requires direct experimental '
                'validation.')
new_concl = ('with the mechanistic and translational focus appropriately placed on luteolin, rosmarinic '
             'acid, perilla aldehyde and apigenin.')
assert replace_in_runs(p_concl, old_concl_v5, new_concl), 'conclusion revert failed'

# ---------- 6. 局限性：删除 Fifth（CMap），恢复 Finally ----------
i = find_idx('Positioning and limitations.')
p_lim = para_list()[i]
old_lim_v5 = ('Fifth, the compound-level orthogonal check based on the Connectivity Map returned '
              'negative connectivity tau for all matched perturbations, indicating that the '
              'immortalized cell-line reference context does not reproduce the in vivo mapping; this '
              'context mismatch, together with the limited specificity of a 23-gene reverse-matching '
              'signature, means that compound-level transcriptional support remains absent and must be '
              'sought in disease-relevant experimental models. Finally, the mapping is descriptive of the '
              'mouse recovery brain and requires validation in human ICH tissue before clinical '
              'translation.')
new_lim = ('Finally, the mapping is descriptive of the mouse recovery brain and requires validation in '
           'human ICH tissue before clinical translation.')
assert replace_in_runs(p_lim, old_lim_v5, new_lim), 'limitations revert failed'

# ---------- 7. 删除参考文献 [39] ----------
i = find_idx('[39] Corsello SM')
p_39 = para_list()[i]
drop_para(p_39)

# ---------- 8. 修正 [27] 刊名：Mol Neurobiol -> Metabolic Brain Disease ----------
i = find_idx('[27] Liu Y')
p_27 = para_list()[i]
# 原文含 DOI，只替换刊名部分，避免全串不匹配
assert replace_in_runs(p_27, 'Mol Neurobiol. 2025. DOI: 10.1007/s11011-025-01752-1.',
                       'Metabolic Brain Disease. 2025. DOI: 10.1007/s11011-025-01752-1.'), '[27] journal fix failed'

d.save(DST)
print('V6 saved:', DST)
print('段落数:', len(d.paragraphs), '表格数:', len(d.tables))
