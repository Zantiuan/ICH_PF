# -*- coding: utf-8 -*-
"""V15 -> V16: rewrite 3.5 / 3.6 according to the new statistical analyses
(linear mixed-effects models for phase & time-trend; Spearman correlation for
pseudotime vs injury days), and append the corresponding statistical methods
to Section 2.9. Also qualify the Discussion paragraph that lists genes whose
phase differences were not statistically significant.
"""
import shutil
from docx import Document

SRC = r"C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V15.docx"
DST = r"C:/Users/Administrator/WorkBuddy/2026-11-22-15-43-29/紫苏脑出血snRNA-seq三重映射论文_V16.docx"

shutil.copyfile(SRC, DST)
doc = Document(DST)


def replace_para(idx, text):
    p = doc.paragraphs[idx]
    p.clear()
    p.add_run(text)


# ---------------------------------------------------------------- Section 2.9
# Append the mixed-model and Spearman methods to paragraph 40 (end of 2.9).
p40 = doc.paragraphs[40]
p40.add_run(
    " For the temporal analyses reported in Sections 3.5 and 3.6, two complementary "
    "approaches were applied to the biological-unit-averaged log-normalized expression "
    "of each target gene. Linear mixed-effects models (nlme) were fitted with a fixed "
    "effect of recovery phase (acute phase [days 1 and 3] as the reference level versus "
    "recovery phase [days 14 and 28]) or of injury days as a continuous predictor "
    "(naive = 0, day 1 = 1, day 3 = 3, day 7 = 7, day 14 = 14, day 28 = 28), each with "
    "a random intercept for mouse to account for within-mouse correlation; P values "
    "were derived from t-tests of the fixed-effect estimates. The association between "
    "pseudotime and injury days was tested with Spearman rank correlation, computed "
    "separately for each Slingshot lineage and pooled across all nucleus-lineage "
    "assignments."
)

# ---------------------------------------------------------------- Section 3.5
text_35 = (
    "Slingshot resolved 10 trajectories that share a common trunk through clusters "
    "5\u201317\u20131\u201311 and span the six time points from naive controls to day 28 "
    "(Figure 7, Figure 8; Table 3). To test whether the trajectory order quantitatively "
    "mirrors the temporal sequence of ICH recovery, we correlated the pseudotime of "
    "every nucleus with its injury day (naive = 0, day 1 = 1, day 3 = 3, day 7 = 7, "
    "day 14 = 14, day 28 = 28) by Spearman rank correlation, computed for each of the "
    "10 lineages and pooled across all nuclei. None of the lineages showed a "
    "statistically significant correlation between pseudotime and injury day (Spearman "
    "rho between \u22120.006 and 0.007, P \u2265 0.17 for all lineages; pooled analysis of "
    "all 445,699 nucleus\u2013lineage assignments gave rho = 0.001, P = 0.508), indicating "
    "that the pseudotime axis captures the continuity of transcriptional states along "
    "the trajectory rather than a linear synchronization with injury time. The "
    "trajectory structure is nevertheless descriptively consistent with the temporal "
    "sequence of ICH recovery: the skeleton plot (Figure 7) shows the branching "
    "topology with the shared trunk, and the timepoint-colored UMAP (Figure 8) shows "
    "the pseudotime progression of nuclei across the recovery timeline. Each of the 10 "
    "lineages is anchored to the common trunk and then diverges into a terminal "
    "cluster (Table 3); the total of 445,699 nucleus\u2013lineage assignments reflects the "
    "multi-lineage assignment of individual nuclei rather than unique cell counts. The "
    "cell-type composition of individual trajectories further indicated that microglial "
    "and endothelial targets act predominantly during the acute-inflammation phase, "
    "whereas oligodendrocyte- and astrocyte-associated targets dominate the later "
    "remodeling phase, consistent with the temporal dynamics of neuroinflammation and "
    "myelin repair reported for this atlas[3]."
)
replace_para(69, text_35)

# ---------------------------------------------------------------- Section 3.6
text_36 = (
    "To address the recovery-phase framing directly, we quantified the expression of "
    "the 23 targets across the six time points (naive, day 1, day 3, day 7, day 14 and "
    "day 28) and formally tested the recovery phase (days 14 and 28) against the acute "
    "phase (days 1 and 3) with linear mixed-effects models including a fixed phase "
    "effect and a random intercept for mouse (Figure 9). Nine of the 23 targets showed "
    "a statistically significant phase difference (P < 0.05), demonstrating systematic "
    "temporal remodeling rather than static expression for a substantial subset of the "
    "targets. Seven targets were significantly down-regulated during the recovery "
    "phase: the MAPK and stress-signaling genes Mapk1 (estimate \u22120.237, "
    "P = 6.7 \u00d7 10\u207b\u2074) and Mapk8 (\u22120.097, P = 0.031), Sod2 (\u22120.080, "
    "P = 0.011), the cell-cycle inhibitor Cdkn1a (\u22120.065, P = 0.037), the hypoxia "
    "factor Hif1a (\u22120.072, P = 7.6 \u00d7 10\u207b\u2074) and Mtor (\u22120.076, "
    "P = 0.0013), together with the apoptotic initiator Casp8 (\u22120.011, P = 0.031). "
    "Two antioxidant genes were significantly up-regulated during the recovery phase, "
    "Nqo1 (estimate 0.013, P = 0.013) and Cat (0.042, P = 0.048). The remaining 14 "
    "targets, including Nfkb1, Bcl2, Sod1, Gpx1 and Hmox1, displayed directional changes "
    "of comparable magnitude but did not reach statistical significance (P > 0.05) and "
    "should therefore be interpreted as descriptive observations only. In a "
    "complementary time-trend model with injury days as a continuous predictor "
    "(naive = 0, day 1 = 1, day 3 = 3, day 7 = 7, day 14 = 14, day 28 = 28), four "
    "targets declined significantly with time \u2014 Mapk1 (slope \u22120.010 per day, "
    "P = 0.014), Cdkn1a (\u22120.0037 per day, P = 0.0018), Hif1a (\u22120.0023 per day, "
    "P = 0.020) and Mtor (\u22120.0027 per day, P = 0.040) \u2014 confirming the acute-phase "
    "elevation and progressive resolution of these signaling genes. This pattern is "
    "consistent with a shift from acute inflammatory and hypoxic signaling toward "
    "antioxidant and repair programs during recovery, and it aligns with the reported "
    "resolution of neuroinflammation and onset of myelin repair in this atlas[3]."
)
replace_para(77, text_36)

# ---------------------------------------------------------------- Discussion
text_disc = (
    "The temporal analysis directly addresses the recovery-phase framing of the "
    "study. The statistically supported shift from acute-phase inflammatory and "
    "hypoxic signaling (Mapk1, Mapk8, Cdkn1a, Hif1a) toward recovery-phase antioxidant "
    "and repair programs (Nqo1, Cat) mirrors the resolution of neuroinflammation and "
    "the onset of myelin repair that the original atlas reported[3], and is consistent "
    "with the broader understanding of white-matter repair and oligodendroglial "
    "remodeling after stroke[31,32,33]. Several additional targets (Hmox1, Sod1, "
    "Nfkb1, Bcl2, Gpx1) showed directional changes in the same direction but did not "
    "reach statistical significance in the mixed-effects models, and their temporal "
    "patterns should be interpreted as descriptive. This temporal remodeling is a key "
    "link between the triple mapping and the recovery phenotype: it suggests that "
    "perilla components with antioxidant and anti-inflammatory profiles (luteolin, "
    "rosmarinic acid, apigenin, perilla aldehyde) are most plausibly acting on "
    "recovery-phase programs, whereas the hypoxia/angiogenic targets of perilla ketone "
    "relate more to the acute vascular response."
)
replace_para(90, text_disc)

doc.save(DST)
print("V16 saved:", DST)
print("paragraphs:", len(doc.paragraphs), "tables:", len(doc.tables))
