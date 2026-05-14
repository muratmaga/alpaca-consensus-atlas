#!/usr/bin/env python3
"""Generate Models_ds_fem (7F/sp = 21) and Models_ds_mix (5M+5F/sp = 30)
from Models_ds + Hominoidae.csv. Uses symlinks (no file duplication).

Random seed 42 for reproducibility.
"""
import csv, json, os, random, re, shutil, sys

APES_DIR = "/data/hps/home/amaga/magalab/user/amaga/ALPACA/apes"
MODELS_DS = os.path.join(APES_DIR, "Models_ds")
SPECIES_CSV = os.path.join(MODELS_DS, "species_map.csv")
HOM_CSV = os.path.join(APES_DIR, "Hominoidae.csv")
SEED = 42

# 1. Load species map (filename -> species)
species = {}
with open(SPECIES_CSV) as f:
    for row in csv.DictReader(f):
        species[row["filename"]] = row["species"]
print(f"loaded {len(species)} specimens from species_map.csv")

# 2. Build sex map from Hominoidae (filename -> sex)
sex_of = {}
with open(HOM_CSV, encoding="latin-1") as f:
    for row in csv.DictReader(f):
        abbr = row.get("Museum Abbreviation", "").strip()
        cat  = re.sub(r"\D", "", row.get("Catalog Number", "").strip())
        if abbr and cat:
            sex_of[f"{abbr}{cat}.ply"] = row.get("Sex/Stage", "").strip()
print(f"loaded sex info for {len(sex_of)} entries from Hominoidae.csv")

# 3. Group our specimens by (species, sex)
groups = {}
for fn, sp in species.items():
    sx = sex_of.get(fn, "")
    groups.setdefault((sp, sx), []).append(fn)
for k in sorted(groups):
    print(f"  {k}: {len(groups[k])}")

# 4. Select subsets
rng = random.Random(SEED)
def pick(sp, sex, n):
    pool = sorted(groups.get((sp, sex), []))
    if len(pool) < n:
        raise RuntimeError(f"Need {n} {sex} {sp}, only have {len(pool)}")
    return rng.sample(pool, n)

species_list = sorted({sp for (sp, _) in groups})
print(f"\nspecies: {species_list}")

fem_files, mix_files = [], []
for sp in species_list:
    fem_files += pick(sp, "Female", 7)
    mix_m = pick(sp, "Male", 5)
    mix_f = pick(sp, "Female", 5)
    mix_files += mix_m + mix_f

fem_files = sorted(fem_files)
mix_files = sorted(mix_files)
print(f"\nfem subset: {len(fem_files)} specimens")
print(f"mix subset: {len(mix_files)} specimens")

# 5. Materialize subset dirs (symlinks + references.json + species_map.csv)
def make_subset(name, files):
    out = os.path.join(APES_DIR, name)
    if os.path.exists(out):
        shutil.rmtree(out)
    os.makedirs(out)
    # symlinks for each ply
    for fn in files:
        src = os.path.join(MODELS_DS, fn)
        dst = os.path.join(out, fn)
        if not os.path.exists(src):
            raise RuntimeError(f"missing src: {src}")
        os.symlink(src, dst)
    # references.json (1-indexed dict; keys zero-padded to 3 digits to match
    # apes_submit_gpa_atlas.slurm which sets EXPERIMENT_ID=$(printf "%03d" ...))
    refs = {f"{i+1:03d}": fn for i, fn in enumerate(files)}
    with open(os.path.join(out, "apes_references.json"), "w") as f:
        json.dump(refs, f, indent=2)
    # species_map.csv subset
    with open(os.path.join(out, "species_map.csv"), "w") as f:
        f.write("filename,species\n")
        for fn in files:
            f.write(f"{fn},{species[fn]}\n")
    print(f"  wrote {out}/  ({len(files)} symlinks + apes_references.json + species_map.csv)")

make_subset("Models_ds_fem", fem_files)
make_subset("Models_ds_mix", mix_files)

print("\nDone.")
