"""
Stereochemistry detection for TankBind poses.

TankBind differs from Uni-Mol in a way that matters here. Uni-Mol is handed the
conformer in `<ID>_ligand_start_conf.sdf` and repositions it, so that file is the
docking input and the stereochemistry reference. TankBind instead builds its own
conformer with RDKit from the ligand SMILES
(`run_tankbind.py::_predict_ligand_feature` -> `generate_sdf_from_smiles_using_rdkit`)
and writes its predicted pose from that molecule.

So for TankBind the reference is `output/rdkit/<ID>_ligand.sdf`. Using start_conf instead
would be wrong twice over: the atom ordering is different (start_conf carries hydrogens,
TankBind's molecule does not), and the stereochemistry TankBind was asked to reproduce is
whatever RDKit embedded, not whatever was in start_conf.

Using the crystal ligand as the reference would be worse still -- that is the answer.

Both the pose and the reference are heavy-atom only and share an atom ordering by
construction (the pose is literally the reference molecule with new coordinates, via
`write_with_new_coords`). That is asserted per target rather than assumed.
"""
from __future__ import annotations

import os
import sys
import numpy as np
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from posedetect import stereo_tuples, signed_volume
from ezfix import ez_quads, ez_value, inverted_bonds

RDLogger.DisableLog("rdApp.*")


def load_tankbind_pair(pose_path, rdkit_ref_path):
    """Return (pose, ref_heavy, ref_with_h) or (None, None, None).

    ref_with_h is the reference with explicit hydrogens added and coordinates generated,
    because RDKit assigns CIP codes far more reliably with hydrogens present. Hydrogens
    are appended after the heavy atoms, so heavy-atom indices are preserved and the
    mapping back to the pose stays the identity.
    """
    pose = Chem.MolFromMolFile(pose_path, sanitize=True, removeHs=False)
    if pose is None:
        pose = Chem.MolFromMolFile(pose_path, sanitize=False, removeHs=False)
    ref = Chem.MolFromMolFile(rdkit_ref_path, sanitize=True, removeHs=False)
    if ref is None:
        ref = Chem.MolFromMolFile(rdkit_ref_path, sanitize=False, removeHs=False)
    if pose is None or ref is None:
        return None, None, None
    if pose.GetNumAtoms() != ref.GetNumAtoms():
        return None, None, None
    try:
        ref_h = Chem.AddHs(Chem.Mol(ref), addCoords=True)
    except Exception:
        ref_h = ref
    # AddHs appends; verify the heavy block is untouched before relying on identity mapping
    heavy = [a.GetIdx() for a in ref_h.GetAtoms() if a.GetAtomicNum() > 1]
    if heavy != list(range(ref.GetNumAtoms())):
        return None, None, None
    return pose, ref, ref_h


def detect(pose_path, rdkit_ref_path):
    """Return a dict describing inverted tetrahedral centres and E/Z bonds, or None."""
    pose, ref, ref_h = load_tankbind_pair(pose_path, rdkit_ref_path)
    if pose is None:
        return None

    Xp = pose.GetConformer().GetPositions()
    Xr = ref.GetConformer().GetPositions()
    if Xp.shape != Xr.shape:
        return None

    tup = stereo_tuples(ref_h, ref)
    targets, inverted = {}, []
    for centre, t in tup.items():
        sr = np.sign(signed_volume(Xr, t))
        if sr == 0:
            continue
        targets[centre] = int(sr)
        if np.sign(signed_volume(Xp, t)) != sr:
            inverted.append(centre)

    quads = ez_quads(ref_h, ref)
    ez_targets, ez_wrong = ({}, [])
    if quads:
        ez_targets, ez_wrong = inverted_bonds(Xp, Xr, quads)

    return dict(pose=pose, ref=ref, ref_h=ref_h, tuples=tup, targets=targets,
                inverted=inverted, ez_quads=quads, ez_targets=ez_targets,
                ez_inverted=ez_wrong)


def scan(pose_dir, ref_dir, limit=None):
    """Summarise stereochemistry violations across a directory of TankBind poses."""
    import pandas as pd
    rows = []
    names = sorted(f for f in os.listdir(pose_dir) if f.endswith("_tankbind_chosen.sdf"))
    if limit:
        names = names[:limit]
    for f in names:
        tid = f.replace("_tankbind_chosen.sdf", "")
        d = detect(f"{pose_dir}/{f}", f"{ref_dir}/{tid}_ligand.sdf")
        if d is None:
            rows.append(dict(PDB_CCD_ID=tid, status="unreadable"))
            continue
        rows.append(dict(PDB_CCD_ID=tid, status="ok",
                         centres=len(d["targets"]), inverted=len(d["inverted"]),
                         ez_bonds=len(d["ez_targets"]), ez_inverted=len(d["ez_inverted"])))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    pose_dir, ref_dir = sys.argv[1], sys.argv[2]
    df = scan(pose_dir, ref_dir)
    ok = df[df["status"] == "ok"]
    print(f"poses read            : {len(ok)}/{len(df)}")
    if len(ok):
        print(f"with stereocentres    : {int((ok['centres'] > 0).sum())}")
        print(f"with INVERTED centres : {int((ok['inverted'] > 0).sum())}")
        print(f"with wrong E/Z        : {int((ok['ez_inverted'] > 0).sum())}")
        print(f"total centres wrong   : {int(ok['inverted'].sum())} of {int(ok['centres'].sum())}")
    df.to_csv("/home/claude/tankbind_detect.csv", index=False)
