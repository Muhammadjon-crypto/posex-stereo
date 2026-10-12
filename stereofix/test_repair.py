"""
Does the repair operator restore stereochemistry, and what does it cost?

Damage model
------------
A Cartesian-output predictor emits chemically reasonable local geometry and gets the
HANDEDNESS wrong. So the realistic corruption is an epimer: the same molecule with one
or more chiral tags flipped, embedded in 3D, then rigid-body superimposed back onto the
true pose so it occupies the same place in the pocket. Bond lengths and angles are
valid throughout; only configuration is wrong.

An earlier version of this harness simply exchanged the coordinates of two substituents.
That flips the chiral volume but also produces a 1.10 A carbon-carbon bond, which no
model would emit, and which the operator then faithfully preserves because it restrains
local geometry to its input. That damage model was invalid and is not used.
"""
import sys
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolAlign

sys.path.insert(0, "/home/claude/stereofix")
from stereofix import repair, chiral_centres, signed_volume, cip_codes, heavy_rmsd

RDLogger.DisableLog("rdApp.*")

MOLS = {
    "ibuprofen-like":  "C[C@@H](c1ccc(CC(C)C)cc1)C(=O)O",
    "naproxen":        "C[C@H](c1ccc2cc(OC)ccc2c1)C(=O)O",
    "threonine":       "C[C@@H](O)[C@H](N)C(=O)O",
    "chloramphenicol": "OC[C@H](NC(=O)C(Cl)Cl)[C@H](O)c1ccc(cc1)[N+](=O)[O-]",
    "ritonavir-frag":  "CC(C)[C@H](NC(=O)N(C)Cc1csc(n1)C(C)C)C(=O)N[C@H](Cc1ccccc1)C[C@H](O)Cc1ccccc1",
    "sugar-like":      "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O",
    "morphinan-frag":  "CN1CC[C@]23CCCC[C@H]2[C@H]1Cc1ccccc13",
    "statin-frag":     "C[C@@H](CC[C@H](O)C[C@H](O)CC(=O)O)c1ccccc1",
}

FLIP = {Chem.ChiralType.CHI_TETRAHEDRAL_CW:  Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
        Chem.ChiralType.CHI_TETRAHEDRAL_CCW: Chem.ChiralType.CHI_TETRAHEDRAL_CW}


def embed(mol, seed):
    p = AllChem.ETKDGv3(); p.randomSeed = seed
    if AllChem.EmbedMolecule(mol, p) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(mol, maxIters=2000)
    return mol


def build(smiles, seed=0xC0FFEE):
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    return embed(m, seed)


def epimer_pose(smiles, flip_idxs, ref_mol, seed=99):
    """Same molecule with `flip_idxs` chiral tags inverted, embedded and superimposed
    onto ref_mol. Chemically valid geometry, wrong configuration, same pocket."""
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    for i in flip_idxs:
        a = m.GetAtomWithIdx(int(i))
        if a.GetChiralTag() in FLIP:
            a.SetChiralTag(FLIP[a.GetChiralTag()])
    m = embed(m, seed)
    if m is None:
        return None
    # rigid-body superimpose onto the reference pose (atom order is identical)
    amap = [(i, i) for i in range(m.GetNumAtoms())]
    rdMolAlign.AlignMol(m, ref_mol, atomMap=amap)
    return m.GetConformer().GetPositions()


def run():
    rows = []
    for name, smi in MOLS.items():
        ref = build(smi)
        if ref is None:
            print(f"{name:18s} EMBED FAILED"); continue
        X_true = ref.GetConformer().GetPositions()
        centres = chiral_centres(ref)
        if not centres:
            continue
        ref_cip = cip_codes(ref, X_true)
        targets = {a: int(np.sign(signed_volume(X_true, n))) for a, n in centres}
        idx_list = [a for a, _ in centres]

        plans = [idx_list[:1]]
        if len(idx_list) >= 2:
            plans.append(idx_list[:2])
        if len(idx_list) >= 3:
            plans.append(idx_list)            # every centre wrong

        for flips in plans:
            X_bad = epimer_pose(smi, flips, ref)
            if X_bad is None:
                continue
            bad_cip = cip_codes(ref, X_bad)
            wrong_before = sum(1 for k in ref_cip if bad_cip.get(k) != ref_cip[k])
            if wrong_before == 0:
                continue

            X_fix, info = repair(ref, X_bad, targets)
            fix_cip = cip_codes(ref, X_fix)
            wrong_after = sum(1 for k in ref_cip if fix_cip.get(k) != ref_cip[k])

            rows.append(dict(mol=name, centres=len(centres), flipped=len(flips),
                             wrong_before=wrong_before, wrong_after=wrong_after,
                             shift=heavy_rmsd(ref, X_fix, X_bad),
                             max_disp=info["max_disp"]))

    hdr = (f"{'molecule':18s} {'ctr':>3s} {'flip':>4s} {'wrongB':>6s} {'wrongA':>6s} "
           f"{'dRMSD':>7s} {'maxdisp':>7s}")
    print(hdr); print("-" * len(hdr))
    ok = 0
    for r in rows:
        good = r["wrong_after"] == 0
        ok += good
        print(f"{r['mol']:18s} {r['centres']:3d} {r['flipped']:4d} {r['wrong_before']:6d} "
              f"{r['wrong_after']:6d} {r['shift']:7.3f} {r['max_disp']:7.2f}  "
              f"{'OK' if good else 'FAIL'}")
    print("-" * len(hdr))
    print(f"fully repaired: {ok}/{len(rows)} cases")
    tot_b = sum(r["wrong_before"] for r in rows)
    tot_a = sum(r["wrong_after"] for r in rows)
    print(f"stereocentres corrected: {tot_b - tot_a}/{tot_b} "
          f"({100*(tot_b-tot_a)/max(tot_b,1):.1f}%)")
    if rows:
        print(f"median heavy-atom RMSD shift from the input pose: "
              f"{np.median([r['shift'] for r in rows]):.3f} A")


if __name__ == "__main__":
    run()
