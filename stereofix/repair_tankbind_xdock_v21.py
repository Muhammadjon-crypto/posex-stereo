"""
Apply the repair operator to TankBind CROSS-DOCKING poses.

Identical to repair_tankbind.py except for five paths. The operator is frozen: no
weight, margin or cutoff is retuned for cross-docking. Retuning here would make the
cross-dock result a second fit rather than a test of whether the self-dock operator
transfers, which is the only question this run asks.

Receptor note: the clash term uses <ID>_protein.pdb, which in the cross-docking set is
the NON-cognate structure TankBind was docked into (verified distinct from
<ID>_ref_protein.pdb). Using the cognate receptor would be scoring the clash term
against a pocket the predictor never saw.

Same operator as for Uni-Mol (`repair_poses_v2.repair_pose_v2`) with no retuning: the
point of running a second method is to test whether the operator transfers, so changing
its weights for TankBind would destroy the thing being measured. Every weight, margin and
cutoff is left at the value used for Uni-Mol.

The one thing that must change is the stereochemistry reference. Uni-Mol repositions the
conformer it is given, so `<ID>_ligand_start_conf.sdf` is both its input and the reference.
TankBind builds its own conformer with RDKit from the ligand SMILES and writes its pose
from that molecule, so its reference is `rdkit/<ID>_ligand.sdf` — the molecule TankBind
was actually asked to place. Using start_conf would compare against a different atom
ordering and a different embedding; using the crystal ligand would be using the answer.
"""
from __future__ import annotations

import os
import sys
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from posedetect import stereo_tuples, signed_volume
from ezfix import ez_quads, ez_value, inverted_bonds
from repair_poses import protein_atoms, write_pose_checked
from repair_poses_v2 import repair_pose_v2
from tankbind_detect import load_tankbind_pair

RDLogger.DisableLog("rdApp.*")

DATA = "/home/claude/posexdata/posex_set/posex_cross_docking_set"
POSES = "/home/claude/poses_tankbind_xdock"
REFS = "/home/claude/poses_tankbind_xdock/rdkit"
OUT = "/home/claude/poses_tankbind_xdock_v21"
LOG = "/home/claude/repair_log_tankbind_xdock_v21.csv"


def main():
    os.makedirs(OUT, exist_ok=True)
    rows = []
    names = sorted(f for f in os.listdir(POSES) if f.endswith("_tankbind_chosen.sdf"))
    print(f"poses found: {len(names)}")

    for n, f in enumerate(names):
        tid = f.replace("_tankbind_chosen.sdf", "")
        pose_p = f"{POSES}/{f}"
        ref_p = f"{REFS}/{tid}_ligand.sdf"
        dst = f"{OUT}/{tid}.sdf"

        if not os.path.exists(ref_p):
            rows.append(dict(PDB_CCD_ID=tid, status="no_reference"))
            continue

        pose, ref, ref_h = load_tankbind_pair(pose_p, ref_p)
        if pose is None:
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="load_fail"))
            continue

        Xp = pose.GetConformer().GetPositions()
        Xr = ref.GetConformer().GetPositions()

        tup = stereo_tuples(ref_h, ref)
        targets, inv = {}, []
        for centre, t in tup.items():
            sr = np.sign(signed_volume(Xr, t))
            if sr == 0:
                continue
            targets[centre] = int(sr)
            if np.sign(signed_volume(Xp, t)) != sr:
                inv.append(centre)

        quads = ez_quads(ref_h, ref)
        ez_t, ez_w = inverted_bonds(Xp, Xr, quads) if quads else ({}, [])

        if not inv and not ez_w:
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="noop", centres=len(targets),
                             inverted=0, ez_bonds=len(ez_t), ez_inverted=0,
                             rmsd=0.0, max_disp=0.0))
            continue

        prot = protein_atoms(f"{DATA}/{tid}/{tid}_protein.pdb", Xp.mean(axis=0))
        X, info = repair_pose_v2(pose, ref, targets, tup, ez_t, quads, protein_xyz=prot, w_arom=80.0)
        ok, mode = write_pose_checked(pose, X, dst)
        if not ok:
            # the repaired pose cannot be written in a form RDKit reads back, so the
            # original stands. Recorded, never shipped as a repair that silently breaks
            # the downstream alignment stage.
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="write_unreadable",
                             centres=info["centres"], inverted=info["inverted"]))
            continue
        rows.append(dict(PDB_CCD_ID=tid, status="repaired", write_mode=mode,
                         centres=info["centres"], inverted=info["inverted"],
                         ez_bonds=info["ez_bonds"], ez_inverted=info["ez_inverted"],
                         ez_corrected=info["ez_corrected"],
                         corrected=info["corrected_total"],
                         rmsd=info["rmsd"], max_disp=info["max_disp"],
                         ring=len(info["ring_constrained"]),
                         ez_ring=len(info["ez_ring_constrained"]),
                         n_protein=len(prot)))
        if (n + 1) % 100 == 0:
            print(f"  {n+1}/{len(names)}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(LOG, index=False)
    print(df["status"].value_counts().to_string())
    r = df[df["status"] == "repaired"]
    if len(r):
        print(f"\ntargets repaired   : {len(r)}")
        print(f"centres inverted   : {int(r['inverted'].sum())}")
        print(f"E/Z bonds inverted : {int(r['ez_inverted'].sum())}")
        print(f"median pose shift  : {r['rmsd'].median():.3f} A")
    print(f"wrote {len(os.listdir(OUT))} poses to {OUT}")


if __name__ == "__main__":
    main()
