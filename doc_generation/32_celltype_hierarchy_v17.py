# -*- coding: utf-8 -*-
"""V16 -> V17: fix cell-type hierarchy by renaming the category 'Neurons' to
'Other_Neurons' (neurons not further resolved into excitatory/inhibitory
subtypes by marker scoring), so that neuronal subtypes are no longer listed
at the same level as their parent category. Adjectival 'neuronal' and the
subtype narratives (excitatory/inhibitory neurons) are kept.
"""
import shutil
from docx import Document

SRC = r"C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V16.docx"
DST = r"C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V17.docx"

shutil.copyfile(SRC, DST)
doc = Document(DST)


def replace_in_para(p, old, new):
    """Try run-level replacement; fall back to whole-paragraph rewrite."""
    full = p.text
    if old not in full:
        print("  [MISS] not found:", old[:60])
        return False
    for run in p.runs:
        if old in run.text:
            run.text = run.text.replace(old, new)
            print("  [OK] run-level:", old[:50], "->", new[:50])
            return True
    new_full = full.replace(old, new)
    p.clear()
    p.add_run(new_full)
    print("  [OK] para-level:", old[:50], "->", new[:50])
    return True


def set_cell_text(cell, text):
    for para in cell.paragraphs[1:]:
        para._p.getparent().remove(para._p)
    p0 = cell.paragraphs[0]
    for run in p0.runs:
        run.text = ""
    p0.add_run(text)


# ------------------------------------------------------------------ 摘要 [8]
print("[8] abstract:")
replace_in_para(
    doc.paragraphs[8],
    "MAPK genes (Mapk1, Mapk8) on neurons;",
    "MAPK genes (Mapk1, Mapk8) on other neurons;",
)

# ------------------------------------------------------------------ 方法 [19]
print("[19] methods:")
replace_in_para(
    doc.paragraphs[19],
    "nine cell types (Neurons, Inhibitory_Neurons, Excitatory_Neurons, "
    "Astrocytes, Oligodendrocytes, OPC, Microglia, Endothelial and "
    "SmoothMuscle_Pericyte) based on canonical marker-gene expression.",
    "nine cell types (Other_Neurons, Inhibitory_Neurons, Excitatory_Neurons, "
    "Astrocytes, Oligodendrocytes, OPC, Microglia, Endothelial and "
    "SmoothMuscle_Pericyte) based on canonical marker-gene expression, "
    "comprising three neuronal subtypes (Excitatory_Neurons, Inhibitory_Neurons "
    "and Other_Neurons, the latter denoting neurons not further resolved into "
    "excitatory or inhibitory subtypes by marker scoring) and six non-neuronal "
    "types.",
)

# ------------------------------------------------------------------ 3.1 [45]
print("[45] results 3.1:")
replace_in_para(
    doc.paragraphs[45],
    "Neurons were the most abundant population",
    "Other neurons were the most abundant population",
)

# ------------------------------------------------------------------ 3.2 [51]
print("[51] results 3.2:")
replace_in_para(
    doc.paragraphs[51],
    "In neurons, the MAPK genes Mapk1",
    "In other neurons, the MAPK genes Mapk1",
)
replace_in_para(
    doc.paragraphs[51],
    "identifying neurons as the principal MAPK target compartment",
    "identifying other neurons as the principal MAPK target compartment",
)

# ------------------------------------------------------------------ 3.2 [52]
print("[52] results 3.2:")
replace_in_para(
    doc.paragraphs[52],
    "on neurons for MAPK signaling",
    "on other neurons for MAPK signaling",
)

# ------------------------------------------------------------------ 3.2 [53]
print("[53] results 3.2:")
replace_in_para(
    doc.paragraphs[53],
    "Mapk8 in neurons (1.21) and Mapk1 in neurons (1.20)",
    "Mapk8 in other neurons (1.21) and Mapk1 in other neurons (1.20)",
)

# ------------------------------------------------------------------ 3.4 [67]
print("[67] results 3.4:")
replace_in_para(
    doc.paragraphs[67],
    "astrocytes, excitatory and inhibitory neurons, neurons, OPC and "
    "oligodendrocytes",
    "astrocytes, excitatory and inhibitory neurons, other neurons, OPC and "
    "oligodendrocytes",
)

# ------------------------------------------------------------------ Table 2
print("[Table 2] mapped cell type cells:")
t2 = doc.tables[1]
for ri, row in enumerate(t2.rows):
    cell = row.cells[1]
    if cell.text.strip() == "Neurons":
        set_cell_text(cell, "Other_Neurons")
        print(f"  [OK] row {ri}: Neurons -> Other_Neurons")

doc.save(DST)
print("V17 saved:", DST)
print("paragraphs:", len(doc.paragraphs), "tables:", len(doc.tables))
