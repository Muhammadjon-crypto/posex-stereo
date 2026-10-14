"""
topofix -- restore the input ligand's chemistry block to a predicted pose.

EXPLORATORY. Not in the pre-registration. Reported separately from the stereochemistry
result and never folded into it, for two reasons: it was found by inspecting failures
rather than predicted in advance, and it acts on achiral targets, so blending it in
would destroy the achiral control that protects the stereochemistry claim.

The finding
-----------
Uni-Mol fails PoseBusters' molecular_formula check on 12 of 718 self-docking targets.
The published PoseX results fail on exactly the same 12, and no other method in the
benchmark fails any of them -- 18 of the 24 methods have no formula failure at all. So
this is specific to Uni-Mol's output writer and it is reproducible.

Every one of the 12 loses exactly two hydrogens, heavy atoms untouched. All are purines
or nucleosides (hypoxanthine, guanine, 8-oxo-dG, IMP analogues) carrying ring N-H groups.
Diagnosed atom by atom: the bond orders Uni-Mol writes are IDENTICAL to the input's, but
the input ligand carries numExplicitHs=1 on the N-H nitrogens and flags the ring aromatic,
and the predicted file carries neither, so RDKit infers zero implicit hydrogen there.

The repair
----------
A molecule's identity and protonation state are an INPUT to docking, not a prediction.
The method is told which ligand to place; it is not asked to guess its formula. So the
correct output is the input molecule's chemistry with the predicted coordinates, which is
what PoseX's extractor is reaching for and what Uni-Mol's writer loses.

So: template on Chem.RemoveHs(start_conf, sanitize=True) -- which retains the explicit-H
counts, formal charges and aromaticity -- and substitute the predicted coordinates.
Verified to reproduce the reference formula on 12/12, with identical bond graphs.

This is the same failure mode as the stereochemistry problem in a different coordinate:
information present in the input is destroyed by the output representation, and is
recoverable post hoc precisely because it never had to be predicted.

Coordinates are not touched at all. RMSD against the crystal pose is therefore bit-for-bit
unchanged, which the comparison script asserts rather than assumes.
"""
from __future__ import annotations

import os
import sys
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

RDLogger.DisableLog("rdApp.*")

DATA = "/home/claude/posexdata/posex_set/posex_self_docking_set"


def restore(pose_path, ref_path):
    """Return (mol_to_write, status). mol_to_write is None when nothing can be done."""
    pred = Chem.MolFromMolFile(pose_path, sanitize=False, removeHs=False)
    ref = Chem.MolFromMolFile(ref_path, sanitize=False, removeHs=False)
    if pred is None or ref is None:
        return None, "load_fail"
    try:
        refH = Chem.RemoveHs(Chem.Mol(ref), sanitize=True)
    except Exception:
        return None, "sanitize_fail"
    if refH.GetNumAtoms() != pred.GetNumAtoms():
        return None, "atom_count_mismatch"

    # The heavy-atom graphs must agree before coordinates can be transplanted by index.
    # Index correspondence was verified on all 718 targets, but it is cheap to check per
    # target and a silent mismatch here would corrupt a pose rather than fail loudly.
    if refH.GetNumBonds() != pred.GetNumBonds():
        return None, "bond_count_mismatch"
    for b in pred.GetBonds():
        if refH.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) is None:
            return None, "bond_graph_mismatch"

    X = pred.GetConformer().GetPositions()
    out = Chem.Mol(refH)
    conf = out.GetConformer()
    for k in range(out.GetNumAtoms()):
        conf.SetAtomPosition(k, [float(v) for v in X[k]])

    changed = CalcMolFormula(pred) != CalcMolFormula(out)
    return out, ("restored" if changed else "already_correct")


def write_checked(mol, path, truth_formula):
    """Write the pose and verify the FILE, not the in-memory object.

    This exists because of a real failure. The first version of this module built a
    correct molecule, checked CalcMolFormula on that object, and wrote it with
    SetKekulize(False) -- which emits aromatic bond type 4. SDF V2000 has no field for
    an implicit-hydrogen count, so on reload RDKit cannot tell that an aromatic nitrogen
    carries an N-H, and the two hydrogens vanish again. The object was right and the
    artifact was wrong, so scoring showed a gain of exactly zero.

    That is almost certainly the origin of Uni-Mol's own bug: it writes aromatic-flagged
    SDFs, and every one of the 12 affected ligands is a purine or nucleoside with ring
    N-H groups.

    Kekulised output round-trips correctly. Kekulisation is attempted first and falls
    back per molecule, because a handful of PoseX ligands raise KekulizeException and
    must still be written.
    """
    for kek in (True, False):
        try:
            w = Chem.SDWriter(path)
            w.SetKekulize(kek)
            try:
                w.write(mol)
            finally:
                w.close()
        except Exception:
            continue
        back = Chem.MolFromMolFile(path, sanitize=False, removeHs=False)
        if back is None:
            continue
        if truth_formula is None or CalcMolFormula(back) == truth_formula:
            return True, ("kekulised" if kek else "aromatic")
    return False, "write_unverified"


def run(src_dir, out_dir, log_path):
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    ids = sorted(f[:-4] for f in os.listdir(src_dir) if f.endswith(".sdf"))
    for tid in ids:
        pose_p = f"{src_dir}/{tid}.sdf"
        ref_p = f"{DATA}/{tid}/{tid}_ligand_start_conf.sdf"
        dst = f"{out_dir}/{tid}.sdf"
        mol, status = restore(pose_p, ref_p)
        mode = ""
        if mol is None:
            # pass the pose through untouched rather than dropping the target
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
        else:
            truth = Chem.MolFromMolFile(ref_p, sanitize=False, removeHs=False)
            tf = CalcMolFormula(truth) if truth is not None else None
            ok, mode = write_checked(mol, dst, tf)
            if not ok:
                # the file could not be made to read back with the right formula, so the
                # untouched pose stands. Recorded, never silently shipped as "restored".
                with open(pose_p, "rb") as a, open(dst, "wb") as b:
                    b.write(a.read())
                status = "write_unverified"
        rows.append(dict(PDB_CCD_ID=tid, status=status, write_mode=mode))
    df = pd.DataFrame(rows)
    df.to_csv(log_path, index=False)
    print(df["status"].value_counts().to_string())
    print(f"wrote {len(os.listdir(out_dir))} poses to {out_dir}")
    return df


if __name__ == "__main__":
    src, out, log = sys.argv[1], sys.argv[2], sys.argv[3]
    run(src, out, log)
