# -*- coding: utf-8 -*-
"""Build the V46-faithful Zenodo archive file set (V2).

Baseline: the frozen V22 archive under upload_package/zenodo
(DOI 10.5281/zenodo.25534991).
Rewrite it into the V46 deliverable file set:
  - 01_manuscript: 紫苏脑出血snRNA-seq三重映射论文_V46.docx (+ its figures)
  - 02_figures: 更新 graphical_abstract（V46 版）、新增 Figure 2（UMAP + 九类细胞组成）
  - 03_results / 04_supplementary / 05_objects / 06_code: 保留并同步 V46 版本
Outputs:
  - zenodo_v2/files/<layout>/           ready-to-upload layout
  - zenodo_v2/PF_ICH_zenodo_v2.zip       committed layout for Zenodo upload
  - zenodo_v2/manifest.json             file list + MD5 + checksum
Usage: python zenodo_build_v2.py [output_dir]
"""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import zipfile
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
UPLOAD = BASE / "upload_package" / "zenodo"
MANUSCRIPT = BASE / "紫苏脑出血snRNA-seq三重映射论文_V46.docx"
OUT_DIR = Path(sys.argv[1]) if len(sys.argv) > 1 else BASE / "zenodo_v2"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_of_zip(path):
    return md5(path)


def layout_spec():
    """Canonical V46 file layout relative to OUT_DIR."""
    return {
        "01_manuscript": {
            "紫苏脑出血snRNA-seq三重映射论文_V46.docx": MANUSCRIPT,
        },
        "02_figures": {
            "graphical_abstract.png": BASE / "tmp_r16c/graphical_abstract_v44.png",
            "figure2.png": BASE / "tmp_r16c/figure2_v43.png",
        },
        "03_results": {
            "between_animal_SD.csv": UPLOAD / "03_results/between_animal_SD.csv",
            "target_mean_expr.csv": UPLOAD / "03_results/target_mean_expr.csv",
        },
        "04_supplementary": {
            "Table_S1_connectivity_map_perilla_summary.csv":
                UPLOAD / "04_supplementary/Table_S1_connectivity_map_perilla_summary.csv",
            "Table_S2_per_mouse_target_expression.csv":
                UPLOAD / "04_supplementary/Table_S2_per_mouse_target_expression.csv",
        },
        "05_objects": {
            "cell_metadata.rds": UPLOAD / "05_objects/cell_metadata.rds",
            "umap_embedding.rds": UPLOAD / "05_objects/umap_embedding.rds",
            "hdwgcna_modules_kme.csv": UPLOAD / "05_objects/hdwgcna_modules_kme.csv",
        },
        "06_code": {
            "code_snapshot.zip": UPLOAD / "06_code/code_snapshot.zip",
        },
    }


def rel(path):
    """POSIX relative path of a file inside the new layout."""
    return str(Path(path).relative_to(OUT_DIR))


def build():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    layout = layout_spec()

    # --- 1. overlay V46 manuscript (+ figures) into 01_manuscript ---
    mani_dir = OUT_DIR / "01_manuscript"
    mani_dir.mkdir(parents=True, exist_ok=True)
    for rel_path, src in layout["01_manuscript"].items():
        dst = mani_dir / rel_path
        if src.exists():
            shutil.copyfile(src, dst)
        elif src.name == MANUSCRIPT.name:
            shutil.copyfile(MANUSCRIPT, dst)

    # --- 2. overlay updated figures into 02_figures ---
    fig_dir = OUT_DIR / "02_figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    for rel_path, src in layout["02_figures"].items():
        dst = fig_dir / rel_path
        if src.exists():
            shutil.copyfile(src, dst)
    # V46 正式版 Graphical Abstract replaces the older V45 one
    gsa = layout["02_figures"]["graphical_abstract.png"]
    if gsa != MANUSCRIPT.name and gsa.exists():
        shutil.copyfile(gsa, fig_dir / "graphical_abstract.png")
    # Figure 2: pre-generated 600-dpi figure first; regenerate if absent
    fig2 = layout["02_figures"]["figure2.png"]
    if not Path(fig2).exists():
        script = BASE / "tmp_r16c/make_fig2_v43.R"
        if script.exists():
            subprocess.run(script, capture_output=True, text=True, timeout=600)
        else:
            print("[warn] R script missing, skipping Figure 2 regeneration")

    # --- 3. keep 03/04/05/06 untouched ---
    for sub in ("03_results", "04_supplementary", "05_objects", "06_code"):
        d = OUT_DIR / sub
        d.mkdir(parents=True, exist_ok=True)
        shutil.copytree(UPLOAD / sub, d, dirs_exist_ok=True)

    # --- 4. package as the V2 archive ---
    def make_zip(directory):
        zpath = OUT_DIR / "PF_ICH_zenodo_v2.zip"
        if zpath.exists():
            zpath.unlink()  # clean previous zip before rewriting
        # Write directly to zpath but skip the zip itself in the archive listing,
        # so the output zip is never included in its own archive (avoids
        # self-recursion / unbounded growth).
        skip = {"PF_ICH_zenodo_v2.zip"}
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
            for item in sorted(directory.rglob("*")):
                if not item.is_file():
                    continue
                name = item.relative_to(directory).as_posix()
                if name in skip:
                    continue
                z.write(item, name)
        return zpath

    zpath = make_zip(OUT_DIR)

    # --- 5. manifest ---
    manifest = {
        "version": "PF_ICH_v2",
        "manuscript": "紫苏脑出血snRNA-seq三重映射论文_V46.docx",
        "created_by": "zenodo_build_v2.py",
        "files": [],
    }
    manifest["files"] = [
        {
            "path": item.relative_to(OUT_DIR).as_posix(),
            "source": str(item),
            "md5": md5(item),
            "size_bytes": os.path.getsize(item),
        }
        for item in sorted(OUT_DIR.rglob("*"))
        if item.is_file() and item != zpath
    ]
    manifest["zip"] = {
        "path": str(zpath), "size_bytes": os.path.getsize(zpath),
        "md5": md5_of_zip(zpath),
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2),
                                             encoding="utf-8")

    print("OK layout   :", OUT_DIR)
    print("OK zip      :", zpath)
    print("OK manifest:", OUT_DIR / "manifest.json")
    return manifest


if __name__ == "__main__":
    build()
