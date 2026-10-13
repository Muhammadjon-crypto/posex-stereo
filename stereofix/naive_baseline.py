"""
Baseline 3 of the pre-registration: naive re-embed-and-align.

The obvious cheap alternative to a repair operator. If the pose has the wrong
handedness, throw the pose's internal geometry away: generate a fresh conformer from
the input ligand -- which carries the correct stereochemistry by construction -- and
rigid-body align it onto the predicted pose. The result is guaranteed stereochemically
correct, so the question is not whether it fixes chirality but what it costs in pose
accuracy.

Steelmanned deliberately: N conformers are generated and the one that aligns closest
to the predicted pose is kept, so the baseline is being judged at its best rather than
on a single lucky or unlucky embedding.

Applied to exactly the targets the repair operator touched (detector-positive), with
every other target passed through as raw. Both operators therefore see identical
inputs and the comparison isolates the operator.
"""
from __future__ import annotations

import os
import sys
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

sys.path.insert(0, "/home/claude/stereofix")
from posedetect import load_pair, inverted_centres, stereo_tuples, signed_volume
from repair_poses import write_pose

RDLogger.DisableLog("rdApp.*")

DATA = "/home/claude/posexdata/posex_set/posex_self_docking_set"
RAW = "/home/claude/poses_seed42"
OUT = "/home/claude/poses_naive"
LOG = "/home/claude/naive_log.csv"
N_CONF = 20


def embed_set(ref_with_h, n=N_CONF, seed=0xBEEF):
    """n ETKDGv3 conformers of the input ligand, hydrogens stripped afterwards.

    The input ligand's stereochemistry is read from its own 3D coordinates before
    embedding, so the fresh conformers reproduce it rather than being left undefined.
    """
    m = Chem.Mol(ref_with_h)
    try:
        Chem.AssignStereochemistryFrom3D(m)
    except Exception:
        pass
    m = Chem.AddHs(m, addCoords=True)
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    p.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(m, numConfs=n, params=p)
    if not len(cids):
        p.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(m, numConfs=n, params=p)
    if not len(cids):
        return None, []
    try:
        AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=500)
    except Exception:
        pass
    heavy = Chem.RemoveHs(m, sanitize=False)
    return heavy, list(range(heavy.GetNumConformers()))


def align_best(probe, cids, pose):
    """Rigid-body align each conformer onto the pose; return (coords, rmsd) of the best.

    Atom ordering is shared between the pose and the input ligand (verified 718/718),
    so the atom map is the identity and no substructure match is needed.
    """
    n = pose.GetNumAtoms()
    if probe.GetNumAtoms() != n:
        return None, None
    amap = [(i, i) for i in range(n)]
    best, best_rms = None, None
    for cid in cids:
        try:
            rms = rdMolAlign.AlignMol(probe, pose, prbCid=cid, atomMap=amap)
        except Exception:
            continue
        if best_rms is None or rms < best_rms:
            best_rms = rms
            best = probe.GetConformer(cid).GetPositions().copy()
    return best, best_rms


def main():
    os.makedirs(OUT, exist_ok=True)
    rep = pd.read_csv("/home/claude/repair_log.csv")
    touched = set(rep.loc[rep["inverted"] > 0, "PDB_CCD_ID"])
    print(f"detector-positive targets: {len(touched)}")

    rows = []
    ids = sorted(x[:-4] for x in os.listdir(RAW) if x.endswith(".sdf"))
    for k, tid in enumerate(ids):
        pose_p = f"{RAW}/{tid}.sdf"
        ref_p = f"{DATA}/{tid}/{tid}_ligand_start_conf.sdf"
        dst = f"{OUT}/{tid}.sdf"

        if tid not in touched:
            # pass through untouched, byte for byte
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="passthrough",
                             align_rmsd=0.0, shift=0.0, stereo_ok=np.nan))
            continue

        pred, refH = load_pair(pose_p, ref_p)
        refmol = Chem.MolFromMolFile(ref_p, sanitize=True, removeHs=False)
        if pred is None or refmol is None:
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="load_fail",
                             align_rmsd=np.nan, shift=np.nan, stereo_ok=np.nan))
            continue

        probe, cids = embed_set(refmol)
        X, rms = (None, None)
        if probe is not None:
            X, rms = align_best(probe, cids, pred)

        if X is None:
            # embedding or alignment failed: the baseline has nothing to offer here,
            # so the raw pose stands. Recorded, not silently dropped.
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="embed_fail",
                             align_rmsd=np.nan, shift=np.nan, stereo_ok=np.nan))
            continue

        X0 = pred.GetConformer().GetPositions()
        shift = float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1))))

        # did it actually land correct-handed? checked the same way as the operator
        tup = stereo_tuples(refmol, refH)
        Xr = refH.GetConformer().GetPositions()
        ok = all(np.sign(signed_volume(X, t)) == np.sign(signed_volume(Xr, t))
                 for t in tup.values()) if tup else np.nan

        write_pose(pred, X, dst)
        rows.append(dict(PDB_CCD_ID=tid, status="reembedded",
                         align_rmsd=rms, shift=shift, stereo_ok=ok))

        if (k + 1) % 100 == 0:
            print(f"  {k+1}/{len(ids)}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(LOG, index=False)
    r = df[df["status"] == "reembedded"]
    print(f"\nre-embedded      : {len(r)}")
    print(f"embed/load fail  : {int((df['status'].isin(['embed_fail','load_fail'])).sum())}")
    print(f"median shift     : {r['shift'].median():.3f} A")
    print(f"median align rmsd: {r['align_rmsd'].median():.3f} A")
    print(f"stereo correct   : {int(r['stereo_ok'].sum(skipna=True))}/{int(r['stereo_ok'].notna().sum())}")
    print(f"wrote {len(os.listdir(OUT))} poses to {OUT}")


if __name__ == "__main__":
    main()
