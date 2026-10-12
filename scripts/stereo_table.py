#!/usr/bin/env python3
"""
Cross-method stereochemistry analysis of the PoseX benchmark.

Reads the 144 per-target PoseBusters result tables released by the PoseX authors
(24 methods x 3 benchmarks x 2 post-processing conditions) and computes, for each:

  rmsd2        fraction of targets with ligand RMSD <= 2 A
  pb_valid     fraction passing RMSD <= 2 A AND all 25 PoseBusters validity checks
               (this is the PoseX success criterion)
  stereo_fail  fraction failing tetrahedral_chirality or double_bond_stereochemistry
  recoverable  targets that are RMSD-correct, pass every NON-stereo check, and fail
               ONLY on stereochemistry -- i.e. would become successes if and only if
               stereochemistry were repaired. This is the headroom for a repair tool.

Usage: python3 stereo_table.py
"""
import os, sys, glob
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA = os.path.join(ROOT, "data", "posex_results")
OUT  = os.path.join(ROOT, "results")

# The 25 PoseBusters validity checks, by column name.
# Indexed by NAME, never by position: the relaxed tables carry a leading unnamed
# index column, so positional slicing is off by one for half the corpus.
CHECKS = [
    "mol_pred_loaded", "mol_true_loaded", "mol_cond_loaded", "sanitization",
    "inchi_convertible", "all_atoms_connected", "molecular_formula",
    "molecular_bonds", "double_bond_stereochemistry", "tetrahedral_chirality",
    "bond_lengths", "bond_angles", "internal_steric_clash",
    "aromatic_ring_flatness", "double_bond_flatness", "internal_energy",
    "protein-ligand_maximum_distance", "minimum_distance_to_protein",
    "minimum_distance_to_organic_cofactors", "minimum_distance_to_inorganic_cofactors",
    "minimum_distance_to_waters", "volume_overlap_with_protein",
    "volume_overlap_with_organic_cofactors", "volume_overlap_with_inorganic_cofactors",
    "volume_overlap_with_waters",
]
STEREO = ["tetrahedral_chirality", "double_bond_stereochemistry"]

# Output parameterisation of each method, taken from its published description.
# CARTESIAN  = emits ligand atom coordinates directly; nothing ties the output to the
#              input molecule's stereocentres.
# CONFORMER  = emits a rigid-body placement and/or torsion angles of a pre-built 3D
#              conformer; stereochemistry is preserved by construction.
# Provisional until each entry is checked against its paper (see notes/parameterisation.md).
PARAM = {
    "alphafold3": "cartesian", "boltz": "cartesian", "boltz1x": "cartesian",
    "chai": "cartesian", "protenix": "cartesian", "rfaa": "cartesian",
    "neuralplexer": "cartesian", "unimol": "cartesian", "tankbind": "cartesian",
    "fabind": "cartesian", "deepdock": "cartesian",
    "glide": "conformer", "gnina": "conformer", "autodock": "conformer",
    "moe": "conformer", "ifd": "conformer", "DS": "conformer",
    "interformer": "conformer", "diffdock": "conformer", "diffdock_l": "conformer",
    "diffdock_pocket": "conformer", "surfdock": "conformer",
    "equibind": "conformer", "dynamicbind": "conformer",
}

def truth(s):
    return s.astype(str).str.strip().eq("True")

def analyse(path):
    df = pd.read_csv(path, low_memory=False)
    present = [c for c in CHECKS if c in df.columns]
    missing = [c for c in CHECKS if c not in df.columns]
    rmsd_col = next(c for c in df.columns if c.startswith("rmsd"))

    rmsd_ok = truth(df[rmsd_col])
    all_ok  = pd.Series(True, index=df.index)
    other_ok = pd.Series(True, index=df.index)
    for c in present:
        t = truth(df[c])
        all_ok &= t
        if c not in STEREO:
            other_ok &= t
    chi_ok = truth(df["tetrahedral_chirality"])
    db_ok  = truth(df["double_bond_stereochemistry"])
    stereo_ok = chi_ok & db_ok
    # non-chirality checks only, for the chirality-specific headroom
    other_chi_ok = pd.Series(True, index=df.index)
    for c in present:
        if c != "tetrahedral_chirality":
            other_chi_ok &= truth(df[c])

    n = len(df)
    recoverable = (rmsd_ok & ~stereo_ok & other_ok)
    recoverable_chi = (rmsd_ok & ~chi_ok & other_chi_ok)
    return dict(
        n=n,
        rmsd2=100 * rmsd_ok.mean(),
        pb_valid=100 * all_ok.mean(),
        chirality_fail_n=int((~chi_ok).sum()),
        chirality_fail=100 * (~chi_ok).mean(),
        dbstereo_fail_n=int((~db_ok).sum()),
        dbstereo_fail=100 * (~db_ok).mean(),
        recoverable_chi_n=int(recoverable_chi.sum()),
        stereo_fail=100 * (~stereo_ok).mean(),
        recoverable_n=int(recoverable.sum()),
        recoverable_pct=100 * recoverable.mean(),
        pb_valid_if_fixed=100 * (all_ok | recoverable).mean(),
        missing_cols=";".join(missing),
    )

def main():
    rows = []
    for path in sorted(glob.glob(os.path.join(DATA, "*.csv"))):
        base = os.path.basename(path)[:-4]
        for pfx in ("selfdock_raw", "selfdock_relax", "xdock_raw", "xdock_relax",
                    "astex_raw", "astex_relax"):
            if base.startswith(pfx + "_"):
                bench, cond = pfx.rsplit("_", 1)
                method = base[len(pfx) + 1:]
                break
        else:
            print("SKIP (unrecognised name):", base, file=sys.stderr); continue
        r = analyse(path)
        r.update(benchmark=bench, condition=cond, method=method,
                 parameterisation=PARAM.get(method, "UNKNOWN"))
        rows.append(r)

    df = pd.DataFrame(rows)[[
        "benchmark", "condition", "method", "parameterisation", "n",
        "rmsd2", "pb_valid", "chirality_fail_n", "chirality_fail",
        "dbstereo_fail_n", "dbstereo_fail", "stereo_fail",
        "recoverable_chi_n", "recoverable_n", "recoverable_pct",
        "pb_valid_if_fixed", "missing_cols"]]
    df = df.sort_values(["benchmark", "condition", "recoverable_n"],
                        ascending=[True, True, False])
    os.makedirs(OUT, exist_ok=True)
    out = os.path.join(OUT, "cross_method_table.tsv")
    df.to_csv(out, sep="\t", index=False, float_format="%.2f")

    print(f"wrote {out}  ({len(df)} rows)\n")
    if (df.parameterisation == "UNKNOWN").any():
        print("UNCLASSIFIED:", sorted(df[df.parameterisation == "UNKNOWN"].method.unique()), "\n")

    for bench in ["selfdock", "xdock", "astex"]:
        for cond in ["raw", "relax"]:
            sub = df[(df.benchmark == bench) & (df.condition == cond)]
            if sub.empty: continue
            print(f"=== {bench} / {cond}  (n={sub.n.iloc[0]} targets, {len(sub)} methods) ===")
            for p in ["cartesian", "conformer"]:
                s = sub[sub.parameterisation == p]
                print(f"  {p:9s} chirality_fail {s.chirality_fail.min():5.2f}% - {s.chirality_fail.max():5.2f}%  "
                      f"(max {int(s.chirality_fail_n.max()):4d} targets)   "
                      f"dbstereo {s.dbstereo_fail.min():5.2f}% - {s.dbstereo_fail.max():5.2f}%   "
                      f"recoverable {int(s.recoverable_n.sum()):4d}")
            c = sub[sub.parameterisation == "cartesian"]
            f = sub[sub.parameterisation == "conformer"]
            for metric in ["chirality_fail", "dbstereo_fail", "stereo_fail"]:
                lo, hi = c[metric].min(), f[metric].max()
                tag = "SEPARATED" if lo > hi else f"overlap (cart min {lo:.2f} <= conf max {hi:.2f})"
                print(f"     {metric:16s}: {tag}")
            worst = f.sort_values("chirality_fail_n", ascending=False).iloc[0]
            print(f"     worst conformer method by chirality: {worst.method} "
                  f"({int(worst.chirality_fail_n)} targets, {worst.chirality_fail:.2f}%)\n")

    top = df[(df.condition == "relax") & (df.benchmark.isin(["selfdock", "xdock"]))]
    top = top.groupby("method").agg(parameterisation=("parameterisation", "first"),
                                    recoverable=("recoverable_n", "sum")).sort_values("recoverable", ascending=False)
    print("=== recoverable targets, selfdock+xdock, after relaxation ===")
    print(top.head(12).to_string())

if __name__ == "__main__":
    main()
