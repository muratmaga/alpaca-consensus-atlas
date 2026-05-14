#!/usr/bin/env python3
"""Downsample all ape PLY models using VTK quadric decimation.

Creates a parallel Models_ds/ directory tree with the same structure as
Models/ but with faces reduced to TARGET_REDUCTION (default 50%).
Preserves SPACE=LPS header so Slicer loads them correctly.

Usage:
    python3 apes_downsample_models.py                    # 50% faces kept
    python3 apes_downsample_models.py --target 0.25      # 25% faces kept (test)

Writes to:
    SRC/../Models_ds/          (all 81 PLYs at root)
    SRC/../Models_ds/Gorilla/  etc.  (per-species symlinks/copies for report scripts)
    SRC/../Models_ds/apes_references.json
"""
import os
import sys
import glob
import shutil
import argparse
import json

import vtk

SRC_ROOT = os.environ.get(
    "MODELS_SRC",
    "/home2/maga/box/PI_Maga/SI_great_ape/Models"
)
DST_ROOT = os.environ.get(
    "MODELS_DST",
    os.path.join(os.path.dirname(SRC_ROOT), "Models_ds")
)

def decimate_ply(src, dst, keep_fraction):
    """Decimate src PLY to keep_fraction of faces, write to dst with SPACE=LPS."""
    r = vtk.vtkPLYReader()
    r.SetFileName(src)
    r.Update()
    n_in = r.GetOutput().GetNumberOfCells()

    d = vtk.vtkQuadricDecimation()
    d.SetInputConnection(r.GetOutputPort())
    d.SetTargetReduction(1.0 - keep_fraction)
    d.Update()
    n_out = d.GetOutput().GetNumberOfCells()

    w = vtk.vtkPLYWriter()
    w.SetFileName(dst)
    w.SetInputConnection(d.GetOutputPort())
    w.AddComment("SPACE=LPS")
    w.Write()

    return n_in, n_out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--target", type=float, default=0.5,
                    help="Fraction of faces to KEEP (default 0.5 = 50%%)")
    args = ap.parse_args()

    keep = args.target
    print(f"Source : {SRC_ROOT}")
    print(f"Dest   : {DST_ROOT}")
    print(f"Target : keep {keep*100:.0f}% of faces")
    print()

    os.makedirs(DST_ROOT, exist_ok=True)

    # Copy references JSON
    refs_src = os.path.join(SRC_ROOT, "apes_references.json")
    refs_dst = os.path.join(DST_ROOT, "apes_references.json")
    if os.path.exists(refs_src):
        shutil.copy2(refs_src, refs_dst)
        print(f"Copied apes_references.json")

    # Decimate all PLYs at root of SRC_ROOT — that's all 81 specimens
    src_plys = sorted(glob.glob(os.path.join(SRC_ROOT, "*.ply")))
    print(f"Found {len(src_plys)} PLYs to decimate\n")

    for i, src in enumerate(src_plys, 1):
        fname = os.path.basename(src)
        dst   = os.path.join(DST_ROOT, fname)
        n_in, n_out = decimate_ply(src, dst, keep)
        print(f"  [{i}/{len(src_plys)}] {fname}: {n_in:,} → {n_out:,} faces ({n_out/n_in*100:.1f}%)")

    print(f"\nDone. Output in {DST_ROOT}")


if __name__ == "__main__":
    main()
