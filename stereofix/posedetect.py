"""
Detect inverted stereocentres in a predicted pose, using only information that is
available at inference time.

The reference for "correct" stereochemistry is the ligand the docking method was GIVEN
(`<ID>_ligand_start_conf.sdf`), never the crystal structure. A repair tool that read the
crystal pose would be using the answer to fix the answer.

Predicted poses from Uni-Mol are heavy-atom only and preserve the input atom ordering, so
atom i of the pose is atom i of RemoveHs(start_conf). Verified on all 718 self-docking
targets: 718/718 direct index correspondence, no substructure matching required.

A stereocentre bearing a hydrogen has only three heavy neighbours in this representation.
For those, the centre atom itself is used as the fourth vertex of the signed volume:

    4 heavy neighbours : V = (a-d) . [(b-d) x (c-d)]        d = 4th neighbour
    3 heavy neighbours : V = (a-p) . [(b-p) x (c-p)]        p = the stereocentre

Both are determinants over a fixed vertex ordering, so the same gradient code applies and
only the SIGN is ever compared -- between the reference and the pose, using the identical
ordering. The absolute convention never matters.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem


def load_pair(pose_path, ref_path):
    """Return (pred_mol, ref_heavy_mol) or (None, None).

    ref_heavy has hydrogens removed so its atom indexing matches the pose.
    """
    pred = Chem.MolFromMolFile(pose_path, sanitize=True, removeHs=False)
    if pred is None:
        pred = Chem.MolFromMolFile(pose_path, sanitize=False, removeHs=False)
    ref = Chem.MolFromMolFile(ref_path, sanitize=True, removeHs=False)
    if ref is None:
        ref = Chem.MolFromMolFile(ref_path, sanitize=False, removeHs=False)
    if pred is None or ref is None:
        return None, None
    try:
        refH = Chem.RemoveHs(Chem.Mol(ref), sanitize=False)
    except Exception:
        refH = ref
    return pred, refH


def stereo_tuples(mol_with_h, mol_heavy, elements=("C",)):
    """Stereocentres to enforce, as {heavy_atom_idx: (i0,i1,i2,i3)}.

    Centres are taken from the hydrogen-bearing reference, where RDKit can assign CIP
    codes reliably, then expressed over heavy-atom indices. Only centres that RDKit gives
    a _CIPCode are used: an atom can carry a chiral tag without being a genuine
    stereocentre, and "repairing" those would distort geometry for no benefit.
    """
    m = Chem.Mol(mol_with_h)
    try:
        Chem.AssignStereochemistryFrom3D(m)
    except Exception:
        return {}
    # map hydrogen-bearing indices -> heavy indices by walking heavy atoms in order
    heavy_order = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    h2heavy = {h: k for k, h in enumerate(heavy_order)}

    out = {}
    for a in m.GetAtoms():
        if not a.HasProp("_CIPCode"):
            continue
        # Only carbon by default. RDKit assigns CIP codes to phosphate phosphorus from the
        # bond orders written in the file, but its oxygens are equivalent by resonance, so
        # the centre is not a real stereocentre and InChI -- what PoseBusters compares --
        # does not record it. Measured: of the centres flagged as inverted that PoseBusters
        # considered fine, 21/26 were P; of those it agreed with, 261/265 were C.
        if elements and a.GetSymbol() not in elements:
            continue
        if a.GetIdx() not in h2heavy:
            continue
        centre = h2heavy[a.GetIdx()]
        nbrs = [h2heavy[n.GetIdx()] for n in a.GetNeighbors()
                if n.GetAtomicNum() > 1 and n.GetIdx() in h2heavy]
        if len(nbrs) == 4:
            out[centre] = tuple(nbrs)
        elif len(nbrs) == 3:
            out[centre] = (nbrs[0], nbrs[1], nbrs[2], centre)
        # fewer than 3 heavy neighbours: not resolvable from heavy atoms alone
    return out


def signed_volume(X, t):
    a, b, c, d = (X[i] for i in t)
    return float(np.dot(a - d, np.cross(b - d, c - d)))


def inverted_centres(pred_mol, ref_mol_with_h, ref_heavy):
    """Return (targets, inverted, tuples).

    targets  : {centre: desired sign}   taken from the reference conformer
    inverted : [centre, ...]            centres whose sign is wrong in the pose
    """
    tup = stereo_tuples(ref_mol_with_h, ref_heavy)
    if not tup:
        return {}, [], {}
    Xr = ref_heavy.GetConformer().GetPositions()
    Xp = pred_mol.GetConformer().GetPositions()
    if Xr.shape != Xp.shape:
        return {}, [], {}
    targets, inv = {}, []
    for centre, t in tup.items():
        sr = np.sign(signed_volume(Xr, t))
        sp = np.sign(signed_volume(Xp, t))
        if sr == 0:
            continue
        targets[centre] = int(sr)
        if sp != sr:
            inv.append(centre)
    return targets, inv, tup
