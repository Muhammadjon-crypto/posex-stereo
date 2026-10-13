"""
Three-way paired comparison: raw output, naive re-embed-and-align, stereochemistry repair.

Everything is keyed on PDB_CCD_ID, never on row position: the three result tables are
produced by separate runs and are not guaranteed to share an ordering.

PoseX success is RMSD <= 2 A AND all 25 PoseBusters checks passing. Both components are
reported separately as well, because an operator can trade one for the other and the
joint metric alone would hide that.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import binomtest

B = "/home/claude/cataai/posex/data/benchmark"
CHECKS = ["mol_pred_loaded", "mol_true_loaded", "mol_cond_loaded", "sanitization",
          "inchi_convertible", "all_atoms_connected", "molecular_formula",
          "molecular_bonds", "double_bond_stereochemistry", "tetrahedral_chirality",
          "bond_lengths", "bond_angles", "internal_steric_clash",
          "aromatic_ring_flatness", "double_bond_flatness", "internal_energy",
          "protein-ligand_maximum_distance", "minimum_distance_to_protein",
          "minimum_distance_to_organic_cofactors",
          "minimum_distance_to_inorganic_cofactors", "minimum_distance_to_waters",
          "volume_overlap_with_protein", "volume_overlap_with_organic_cofactors",
          "volume_overlap_with_inorganic_cofactors", "volume_overlap_with_waters"]


def load(variant):
    p = f"{B}/{variant}/posex_self_dock_benchmark_result_unimol.csv"
    d = pd.read_csv(p)
    assert "PDB_CCD_ID" in d.columns, f"{variant}: no ID column"
    key = "PDB_CCD_ID"
    # Pick the RMSD column by exact name. A substring match is wrong here: the table also
    # carries 'rmsd_<=_2a' (a boolean) and 'kabsch_rmsd', and the boolean sorts first in
    # column order, so a loose match silently yields RMSD <= 2 A for every pose.
    assert "rmsd" in d.columns, f"{variant}: no 'rmsd' column"
    rcol = "rmsd"
    present = [c for c in CHECKS if c in d.columns]
    assert len(present) >= 20, f"{variant}: only {len(present)} check columns found"
    pb = d[present].fillna(False).astype(bool).all(axis=1)
    chi = d["tetrahedral_chirality"].fillna(False).astype(bool)
    r = pd.to_numeric(d[rcol], errors="coerce")
    assert r.notna().all(), f"{variant}: non-numeric RMSD values"
    out = pd.DataFrame({key: d[key], f"rmsd_{variant}": r,
                        f"r2_{variant}": r <= 2.0,
                        f"pb_{variant}": pb,
                        f"chi_{variant}": chi})
    out[f"ok_{variant}"] = out[f"r2_{variant}"] & out[f"pb_{variant}"]
    return out.rename(columns={key: "PDB_CCD_ID"})


def mcnemar(a, b, name_a, name_b):
    """Exact (binomial) McNemar on the discordant pairs."""
    gain = int((~a & b).sum())     # a fails, b passes
    loss = int((a & ~b).sum())
    n = gain + loss
    p = binomtest(gain, n, 0.5).pvalue if n else 1.0
    print(f"  {name_b} vs {name_a}: {name_b} gains {gain}, loses {loss}, "
          f"discordant {n}, exact p = {p:.3g}")
    return gain, loss, p


def main():
    d = load("raw").merge(load("fix"), on="PDB_CCD_ID").merge(load("naive"),
                                                              on="PDB_CCD_ID")
    print(f"targets matched on ID: {len(d)}")
    assert len(d) == 718, "lost targets in the merge"

    rep = pd.read_csv("/home/claude/repair_log.csv")
    touched = set(rep.loc[rep["inverted"] > 0, "PDB_CCD_ID"])
    d["touched"] = d["PDB_CCD_ID"].isin(touched)

    print("\n=== all 718 self-docking targets ===")
    hdr = f"{'variant':10s} {'RMSD<=2A':>9s} {'PB valid':>9s} {'chirality':>10s} {'PoseX success':>14s}"
    print(hdr); print("-" * len(hdr))
    for v, lab in [("raw", "raw"), ("naive", "naive"), ("fix", "repair")]:
        print(f"{lab:10s} {d[f'r2_{v}'].mean()*100:8.2f}% {d[f'pb_{v}'].mean()*100:8.2f}% "
              f"{d[f'chi_{v}'].mean()*100:9.2f}% {d[f'ok_{v}'].mean()*100:13.2f}%")

    print("\n=== paired tests on PoseX success (all 718) ===")
    mcnemar(d["ok_raw"], d["ok_naive"], "raw", "naive")
    mcnemar(d["ok_raw"], d["ok_fix"], "raw", "repair")
    mcnemar(d["ok_naive"], d["ok_fix"], "naive", "repair")

    t = d[d["touched"]]
    print(f"\n=== the {len(t)} targets both operators acted on ===")
    print(hdr); print("-" * len(hdr))
    for v, lab in [("raw", "raw"), ("naive", "naive"), ("fix", "repair")]:
        print(f"{lab:10s} {t[f'r2_{v}'].mean()*100:8.2f}% {t[f'pb_{v}'].mean()*100:8.2f}% "
              f"{t[f'chi_{v}'].mean()*100:9.2f}% {t[f'ok_{v}'].mean()*100:13.2f}%")
    print("\n  paired on those targets:")
    mcnemar(t["ok_raw"], t["ok_naive"], "raw", "naive")
    mcnemar(t["ok_raw"], t["ok_fix"], "raw", "repair")
    mcnemar(t["ok_naive"], t["ok_fix"], "naive", "repair")

    print("\n=== where the naive baseline loses: RMSD damage on acted-on targets ===")
    for v, lab in [("naive", "naive"), ("fix", "repair")]:
        dr = t[f"rmsd_{v}"] - t["rmsd_raw"]
        broke = int((t["r2_raw"] & ~t[f"r2_{v}"]).sum())
        print(f"  {lab:7s} median dRMSD {dr.median():+.3f} A   mean {dr.mean():+.3f} A   "
              f"worst {dr.max():+.2f} A   pushed past 2 A: {broke}")

    # the achiral control carries over: neither operator should touch those targets
    un = d[~d["touched"]]
    same = bool((un["ok_fix"] == un["ok_raw"]).all() and
                (un["ok_naive"] == un["ok_raw"]).all())
    print(f"\nuntouched targets ({len(un)}) identical to raw for both operators: {same}")

    d.to_csv("/home/claude/three_way_comparison.csv", index=False)
    print("wrote /home/claude/three_way_comparison.csv")


if __name__ == "__main__":
    main()
