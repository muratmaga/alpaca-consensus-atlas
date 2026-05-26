"""align_apes_specimens.py — Slicer-only preprocessor.

Aligns the (raw bootstrap + consensus atlas) of one Male and one Female pick
per species, per dataset (Full / MIX / FEM), against
    /tmp/USNM252580-ALIGNED.ply
using ALPACA's FPFH+RANSAC+ICP, then saves the aligned PLYs and a JSON
manifest under models/apes/apes_aligned/.

The three display scripts (display_apes_specimens{,_mix,_fem}.py) read the
manifest and load the aligned PLYs directly — no alignment runs at display
time.

Run inside Slicer's Python console:
    exec(open("/home/maga/Desktop/gpa-experiments/Final_Set/scripts/visualization/align_apes_specimens.py").read())

This is the SINGLE place to edit OVERRIDES if you want to swap a pick. After
editing, re-run this script; the display scripts will then pick up the new
picks via the manifest.
"""
import os
import csv
import json
import shutil
import slicer
import vtk
import numpy as np
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk


# ── User configuration ─────────────────────────────────────────────────────
REPO       = "/home/maga/Desktop/gpa-experiments/Final_Set"
MODELS     = os.path.join(REPO, "models", "apes", "Models_ds")
HOMINID    = os.path.join(REPO, "models", "apes", "Hominoidae.csv")
SPECIES_CSV = os.path.join(MODELS, "species_map.csv")
RESULT_DIR = {
    "full": os.path.join(REPO, "results", "apes-full-no-smoothing"),
    "mix":  os.path.join(REPO, "results", "apes-mix-no-smoothing"),
    "fem":  os.path.join(REPO, "results", "apes-fem-no-smoothing"),
}

REF_PLY    = os.path.join(REPO, "models", "apes", "USNM252580-ALIGNED.ply")
CACHE_DIR  = os.path.join(REPO, "models", "apes", "apes_aligned")

# Optional per-dataset overrides. Keys are (species, sex), values are the
# USNM filename. Anything in OVERRIDES_PER_DATASET wins over the
# alphabetical-first auto-pick. This is the only place to edit picks — the
# display scripts read whatever this preprocessor wrote.
OVERRIDES_PER_DATASET = {
    "full": {
        ("Gorilla", "Female"): "USNM252580.ply",
    },
    "mix":  {},
    "fem":  {},
}

SPECIES_ORDER = ["Gorilla", "Pan_troglodytes", "Pongo_pygmaeus"]
SEXES_FOR = lambda ds: ["Female"] if ds == "fem" else ["Male", "Female"]


# ── ALPACA logic ────────────────────────────────────────────────────────────
try:
    import ALPACA
    _ALPACA_LOGIC = ALPACA.ALPACALogic()
except Exception as exc:
    raise RuntimeError(f"ALPACA is required for this preprocessor: {exc}")

_ALPACA_PARAMS = {
    "projectionFactor":     0.02,
    "pointDensity":         1.0,
    "normalSearchRadius":   2.0,
    "FPFHNeighbors":        100,
    "FPFHSearchRadius":     5.0,
    "distanceThreshold":    3.0,
    "maxRANSAC":            100000,
    "ICPDistanceThreshold": 1.5,
    "alpha":                2.0,
    "beta":                 2.0,
    "CPDIterations":        100,
    "CPDTolerance":         0.001,
    "Acceleration":         False,
    "BCPDFolder":           "",
}


# ── Helpers ─────────────────────────────────────────────────────────────────
def center_polydata(pd):
    """Translate so bounding-box centre is at origin. In-place."""
    b = [0.0] * 6
    pd.GetBounds(b)
    cx, cy, cz = (b[0]+b[1])/2.0, (b[2]+b[3])/2.0, (b[4]+b[5])/2.0
    tx = vtk.vtkTransform(); tx.Translate(-cx, -cy, -cz)
    tf = vtk.vtkTransformPolyDataFilter()
    tf.SetInputData(pd); tf.SetTransform(tx); tf.Update()
    return tf.GetOutput()


def best_transform_to_ref(src_node, ref_node, n_attempts=5):
    """Run FPFH+RANSAC+ICP multiple times against ref_node, return the
    transform with the lowest symmetric mean NN distance on the
    subsampled point clouds. Returns (best_transform, best_rmse)."""
    from scipy.spatial import cKDTree

    src_pts, tgt_pts, src_fpfh, tgt_fpfh, voxel_size, _ = _ALPACA_LOGIC.runSubsample(
        sourceModel=src_node,
        targetModel=ref_node,
        scalingOption=False,
        parameters=_ALPACA_PARAMS,
        usePoissonSubsample=False,
    )
    tgt_kdtree = cKDTree(tgt_pts)

    best_transform = None
    best_rmse = float("inf")
    for attempt in range(n_attempts):
        transform, _ = _ALPACA_LOGIC.estimateTransform(
            sourcePoints=src_pts,
            targetPoints=tgt_pts,
            sourceFeatures=src_fpfh,
            targetFeatures=tgt_fpfh,
            voxelSize=voxel_size,
            scalingOption=False,
            parameters=_ALPACA_PARAMS,
        )
        aligned = _ALPACA_LOGIC.transform_numpy_points(src_pts, transform)
        d_st = float(tgt_kdtree.query(aligned)[0].mean())
        d_ts = float(cKDTree(aligned).query(tgt_pts)[0].mean())
        rmse = 0.5 * (d_st + d_ts)
        if rmse < best_rmse:
            best_rmse = rmse
            best_transform = transform
    return best_transform, best_rmse


def apply_transform_to_node(node, transform):
    """Apply an ALPACA transform to all vertices of node's polydata, in place."""
    pd = node.GetPolyData()
    pts = vtk_to_numpy(pd.GetPoints().GetData()).astype("float64", copy=True)
    aligned = _ALPACA_LOGIC.transform_numpy_points(pts, transform)
    new_pts = vtk.vtkPoints()
    new_pts.SetData(numpy_to_vtk(aligned.astype("float32", copy=True), deep=True))
    pd.SetPoints(new_pts)
    pd.Modified()


def center_node_inplace(node, center_xyz=None):
    """Translate node's polydata so its bounding-box centre (or the supplied
    center_xyz) is at the world origin. In place. Returns the (cx, cy, cz)
    used so callers can share the same centring across paired models."""
    pd = node.GetPolyData()
    if center_xyz is None:
        b = [0.0] * 6
        pd.GetBounds(b)
        center_xyz = ((b[0]+b[1])/2.0, (b[2]+b[3])/2.0, (b[4]+b[5])/2.0)
    cx, cy, cz = center_xyz
    tx = vtk.vtkTransform()
    tx.Translate(-cx, -cy, -cz)
    tf = vtk.vtkTransformPolyDataFilter()
    tf.SetInputData(pd); tf.SetTransform(tx); tf.Update()
    node.SetAndObservePolyData(tf.GetOutput())
    return center_xyz


def load_sex_of():
    """USNM filename → 'Male'/'Female', strict (no '?', no 'questionable', no contradictions)."""
    out = {}
    with open(HOMINID, encoding="latin-1") as fh:
        for row in csv.DictReader(fh):
            cat = (row.get("Catalog Number") or "").strip()
            raw = (row.get("Sex/Stage") or "").strip()
            if not cat or not raw:
                continue
            primary = raw.split(":")[0].strip()
            if primary not in ("Male", "Female"):
                continue
            low = raw.lower()
            if any(s in low for s in ("?", "questionable", "uncertain",
                                       "appears to be", "verbatim")):
                continue
            out[f"USNM{cat}.ply"] = primary
    return out


def load_species_of():
    out = {}
    with open(SPECIES_CSV) as fh:
        for row in csv.DictReader(fh):
            out[row["filename"]] = row["species"]
    return out


def enumerate_dataset_exps(dataset):
    """Walk exp_*/reference.txt and produce list of {id, fname, species, sex}."""
    root = RESULT_DIR[dataset]
    out = []
    for d in sorted(os.listdir(root)):
        if not d.startswith("exp_"):
            continue
        ref = os.path.join(root, d, "reference.txt")
        if not os.path.isfile(ref):
            continue
        fname = open(ref).read().strip()
        out.append({
            "id":      d,
            "fname":   fname,
            "species": SPECIES_OF.get(fname, "unknown"),
            "sex":     SEX_OF.get(fname, ""),
        })
    return out


def pick_for(dataset, species, sex, exps):
    """Override > first alphabetical confident pick."""
    override = OVERRIDES_PER_DATASET.get(dataset, {}).get((species, sex))
    if override:
        for e in exps:
            if e["fname"] == override:
                return e
        print(f"  [{dataset}] OVERRIDE '{override}' not present in dataset — falling back")
    cands = [e for e in exps if e["species"] == species and e["sex"] == sex]
    return cands[0] if cands else None


# ── Setup ───────────────────────────────────────────────────────────────────
if not os.path.isfile(REF_PLY):
    raise RuntimeError(f"Alignment reference not found at {REF_PLY}")
os.makedirs(CACHE_DIR, exist_ok=True)

# Copy reference into cache for record
shutil.copy(REF_PLY, os.path.join(CACHE_DIR, "reference.ply"))
print(f"[setup] reference: {REF_PLY} → {CACHE_DIR}/reference.ply")

# Load reference as a Slicer model node (alignment target)
ref_node = slicer.util.loadModel(REF_PLY)
ref_node.SetName("_align_reference")
if ref_node.GetDisplayNode() is not None:
    ref_node.GetDisplayNode().SetVisibility(False)

# Build maps
SEX_OF     = load_sex_of()
SPECIES_OF = load_species_of()


# ── Per-dataset alignment loop ──────────────────────────────────────────────
def aligned_path(dataset, species, sex, kind):
    return os.path.join(CACHE_DIR, f"{dataset}_{species}_{sex}_{kind}.ply")


def align_pair_and_save(raw_src, atlas_src, raw_out, atlas_out, label,
                        n_attempts=5):
    """Centre raw + atlas with a common translation, run multi-attempt
    FPFH+RANSAC+ICP using the ATLAS (smoother → more reliable FPFH features)
    as the source, then apply the same transform to both raw and atlas and
    save. Returns (ok_raw, ok_atlas, rmse)."""
    if not os.path.isfile(atlas_src):
        print(f"    [skip] missing atlas src: {atlas_src}")
        return False, False, float("nan")
    if not os.path.isfile(raw_src):
        print(f"    [skip] missing raw src: {raw_src}")
        return False, False, float("nan")
    if os.path.isfile(raw_out) and os.path.isfile(atlas_out):
        print(f"    [skip] already cached: {label}")
        return True, True, float("nan")

    print(f"    aligning {label} (atlas-driven, {n_attempts} attempts) ...",
          end=" ", flush=True)
    atlas_node = slicer.util.loadModel(atlas_src)
    raw_node   = slicer.util.loadModel(raw_src)

    # Common centring: use the atlas's bbox centre for both. This puts both
    # models into the same starting frame so a single transform aligns both.
    cxyz = center_node_inplace(atlas_node)
    center_node_inplace(raw_node, center_xyz=cxyz)

    try:
        transform, rmse = best_transform_to_ref(atlas_node, ref_node,
                                                n_attempts=n_attempts)
    except Exception as exc:
        print(f"FAILED: {exc}")
        slicer.mrmlScene.RemoveNode(atlas_node)
        slicer.mrmlScene.RemoveNode(raw_node)
        return False, False, float("nan")

    apply_transform_to_node(atlas_node, transform)
    apply_transform_to_node(raw_node,   transform)

    slicer.util.saveNode(atlas_node, atlas_out)
    slicer.util.saveNode(raw_node,   raw_out)
    slicer.mrmlScene.RemoveNode(atlas_node)
    slicer.mrmlScene.RemoveNode(raw_node)
    print(f"done (rmse={rmse:.3f})")
    return True, True, rmse


for dataset in ("full", "mix", "fem"):
    print(f"\n[{dataset}] ===========================================")
    exps = enumerate_dataset_exps(dataset)
    print(f"  {len(exps)} exps in {RESULT_DIR[dataset]}")
    manifest = {"dataset": dataset, "ref": REF_PLY, "picks": {}}
    for species in SPECIES_ORDER:
        for sex in SEXES_FOR(dataset):
            pick = pick_for(dataset, species, sex, exps)
            if pick is None:
                print(f"  [{species} {sex}] no candidate")
                continue
            print(f"  [{species} {sex}] pick = {pick['fname']} ({pick['id']})")

            raw_src   = os.path.join(MODELS, pick["fname"])
            atlas_src = os.path.join(RESULT_DIR[dataset], pick["id"], "consensus_atlas.ply")
            raw_out   = aligned_path(dataset, species, sex, "raw")
            atlas_out = aligned_path(dataset, species, sex, "atlas")

            ok_raw, ok_atlas, rmse = align_pair_and_save(
                raw_src, atlas_src, raw_out, atlas_out,
                f"{species}/{sex}", n_attempts=5)

            manifest["picks"][f"{species}|{sex}"] = {
                "usnm":   pick["fname"],
                "exp_id": pick["id"],
                "raw":    os.path.basename(raw_out)   if ok_raw   else None,
                "atlas":  os.path.basename(atlas_out) if ok_atlas else None,
                "align_rmse": rmse,
            }

    manifest_path = os.path.join(CACHE_DIR, f"{dataset}_manifest.json")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"  wrote {manifest_path}")

# Clean up the reference node — display scripts will not need it
slicer.mrmlScene.RemoveNode(ref_node)
print(f"\n[done] aligned models + manifests in {CACHE_DIR}/")
