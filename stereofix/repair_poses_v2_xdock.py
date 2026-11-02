"""
Repair operator v2: tetrahedral centres AND double-bond (E/Z) configuration.

v1 (`repair_poses.py`) is left untouched so the main result stays exactly reproducible
from the file that produced it. This module imports v1's machinery and adds the E/Z term,
so the tetrahedral behaviour is the same code, not a copy that can drift.

What is new
-----------
* Double-bond configuration is constrained alongside tetrahedral chirality, using the
  signed quantity f = (v x u).(v x w) from `ezfix` -- same idea as the chiral volume: a
  sign taken from the docking INPUT, never from the crystal pose, and compared using an
  identical atom quadruple so no E/Z labelling convention is involved.
* Wrong double bonds are seeded by rotating one side 180 degrees about the bond axis,
  the exact analogue of the tetrahedral subtree reflection, preserving every bond length
  and angle (verified to 1e-15 A).
* A double bond inside a ring admits no such rotation and is reported as ring-blocked
  rather than distorted, matching how ring-fused tetrahedral centres are handled.

Detection was validated against PoseBusters on all 718 repaired self-docking poses:
9 targets flagged by PoseBusters, 9 by this detector, no false positives and no misses.
"""
from __future__ import annotations

import os
import sys
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.optimize import minimize
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from posedetect import load_pair, inverted_centres, signed_volume, stereo_tuples
from repair_poses import (protein_atoms, subtree, swap_pairs, rigid_swap, restraints,
                          write_pose)
from ezfix import ez_quads, ez_value, ez_grad, inverted_bonds, side_subtree, flip_ez

RDLogger.DisableLog("rdApp.*")

DATA = "/home/claude/posexdata/posex_set/posex_cross_docking_set"


def aromatic_quads(mol):
    """Consecutive atom quadruples around every aromatic ring.

    Each quadruple is four atoms that are coplanar in any chemically sensible aromatic
    ring, so the signed volume determinant over them is zero there and grows as the ring
    buckles. Reusing the determinant rather than fitting a plane means the gradient is the
    one already implemented and gradient-checked for `w_plan`; no new math is introduced.

    Added for v2.1 after v2 bent two fused aromatic rings on 7ZWG_QY2 (cross-docking).
    Pre-registered in notes/2026-10-28-prereg-v21-aromatic.md before implementation.
    """
    quads = []
    for ring in mol.GetRingInfo().AtomRings():
        if not all(mol.GetAtomWithIdx(i).GetIsAromatic() for i in ring):
            continue
        n = len(ring)
        if n < 4:
            continue
        for i in range(n):
            quads.append((ring[i], ring[(i + 1) % n], ring[(i + 2) % n], ring[(i + 3) % n]))
    return quads


def _energy_factory(Xref, tuples_arr, want_chi, ez_quad_arr, want_ez,
                    si, sd, fi, fl, P, tree,
                    w_disp, w_stiff, w_far, w_prot, w_chi, w_ez, w_plan,
                    v_margin, ez_margin, prot_cut, arom_arr=None, w_arom=0.0):
    T = tuples_arr
    W = want_chi

    def energy(flat):
        X = flat.reshape(-1, 3)
        g = np.zeros_like(X)

        d = X - Xref
        e = w_disp * float(np.sum(d * d)); g += 2 * w_disp * d

        if len(si):
            v = X[si[:, 0]] - X[si[:, 1]]; r = np.linalg.norm(v, axis=1); df = r - sd
            e += w_stiff * float(np.sum(df ** 2))
            c = (2 * w_stiff * df / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, si[:, 0], c); np.add.at(g, si[:, 1], -c)

        if len(fi):
            v = X[fi[:, 0]] - X[fi[:, 1]]; r = np.linalg.norm(v, axis=1)
            vio = np.maximum(0.0, fl - r)
            e += w_far * float(np.sum(vio ** 2))
            c = (-2 * w_far * vio / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, fi[:, 0], c); np.add.at(g, fi[:, 1], -c)

        if tree is not None:
            for li, plist in enumerate(tree.query_ball_point(X, prot_cut)):
                for pi in plist:
                    v = X[li] - P[pi]; r = float(np.linalg.norm(v))
                    if 1e-9 < r < prot_cut:
                        vio = prot_cut - r
                        e += w_prot * vio ** 2
                        g[li] += -2 * w_prot * vio * v / r

        for k in range(len(T)):
            i0, i1, i2, i3 = T[k]
            u = X[i0] - X[i3]; v2 = X[i1] - X[i3]; w2 = X[i2] - X[i3]
            cr = np.cross(v2, w2)
            V = float(np.dot(u, cr)); s = W[k]
            vio = v_margin - s * V
            if vio > 0:
                e += w_chi * vio ** 2
                f = -2 * w_chi * vio * s
                da = cr; db = np.cross(w2, u); dc = np.cross(u, v2)
                g[i0] += f * da; g[i1] += f * db; g[i2] += f * dc
                g[i3] += -f * (da + db + dc)

        for k in range(len(ez_quad_arr)):
            q = tuple(int(x) for x in ez_quad_arr[k])
            s = want_ez[k]
            val = ez_value(X, q)
            vio = ez_margin - s * val
            if vio > 0:
                e += w_ez * vio ** 2
                coef = -2 * w_ez * vio * s
                for atom, gv in ez_grad(X, q).items():
                    g[atom] += coef * gv

            # Planarity of the double bond, as the signed volume of (s_a, a, b, s_b)
            # driven to zero. This is not decoration: without it the optimiser settles
            # at a torsion near 90 degrees, where the sign constraint above is
            # technically satisfied but the configuration is geometrically ambiguous and
            # InChI -- the arbiter PoseBusters uses -- refuses to assign one. Measured on
            # the first version of this term: repaired bonds landed at 99, 81, 102, 102
            # and 99 degrees, and every one came back undefined rather than corrected.
            if w_plan > 0.0:
                i0, i1, i2, i3 = q[2], q[0], q[1], q[3]
                u = X[i0] - X[i3]; v2 = X[i1] - X[i3]; w2 = X[i2] - X[i3]
                cr = np.cross(v2, w2)
                V = float(np.dot(u, cr))
                e += w_plan * V * V
                f = 2.0 * w_plan * V
                da = cr; db = np.cross(w2, u); dc = np.cross(u, v2)
                g[i0] += f * da; g[i1] += f * db; g[i2] += f * dc
                g[i3] += -f * (da + db + dc)

        # v2.1: hold aromatic rings flat. Same determinant, same gradient, driven to zero.
        # Without it the E/Z and clash terms can lower the objective by buckling a ring,
        # which is what cost 7ZWG_QY2 under v2. w_arom defaults to 0.0, so v2 behaviour is
        # reproduced exactly by this file and every v2 result remains regenerable from it.
        if w_arom > 0.0 and arom_arr is not None and len(arom_arr):
            for k in range(len(arom_arr)):
                i0, i1, i2, i3 = arom_arr[k]
                u = X[i0] - X[i3]; va = X[i1] - X[i3]; wa = X[i2] - X[i3]
                cr = np.cross(va, wa)
                V = float(np.dot(u, cr))
                e += w_arom * V * V
                f = 2.0 * w_arom * V
                da = cr; db = np.cross(wa, u); dc = np.cross(u, va)
                g[i0] += f * da; g[i1] += f * db; g[i2] += f * dc
                g[i3] += -f * (da + db + dc)

        return e, g.ravel()

    return energy


def repair_pose_v2(pred, ref_heavy, targets, tuples, ez_targets, ez_quads_map,
                   protein_xyz=None, w_disp=1.0, w_stiff=60.0, w_far=40.0, w_prot=60.0,
                   w_chi_hi=400.0, w_chi_lo=120.0, w_ez_hi=400.0, w_ez_lo=120.0,
                   w_plan=80.0, w_arom=0.0, ez_margin=2.5,
                   prot_cut=3.0, maxiter=600, max_starts=3):
    X0 = pred.GetConformer().GetPositions()

    keys = sorted(targets)
    tup = [tuples[c] for c in keys]
    want = [targets[c] for c in keys]
    wrong_chi = [k for k, c in enumerate(keys)
                 if np.sign(signed_volume(X0, tuples[c])) != targets[c]]

    ez_keys = sorted(ez_targets)
    ez_quad = [ez_quads_map[b] for b in ez_keys]
    ez_want = [ez_targets[b] for b in ez_keys]
    wrong_ez = [k for k, b in enumerate(ez_keys)
                if np.sign(ez_value(X0, ez_quads_map[b])) != ez_targets[b]]

    if not wrong_chi and not wrong_ez:
        return X0.copy(), {"inverted": 0, "ez_inverted": 0, "corrected_total": 0,
                           "ez_corrected": 0, "satisfied_total": len(keys),
                           "ez_satisfied": len(ez_keys), "centres": len(keys),
                           "ez_bonds": len(ez_keys), "rmsd": 0.0, "max_disp": 0.0,
                           "ring_constrained": [], "ez_ring_constrained": []}

    si, sd, fi, fl = restraints(pred, X0)
    P = protein_xyz if protein_xyz is not None and len(protein_xyz) else None
    tree = cKDTree(P) if P is not None else None

    per, ring = {}, []
    for k in wrong_chi:
        c = keys[k]
        real = [i for i in tuples[c] if i != c]
        cands = swap_pairs(pred, c, real)
        if not cands:
            ring.append(c)
        per[k] = cands[:max_starts]

    ez_flip, ez_ring = {}, []
    for k in wrong_ez:
        a, b = ez_keys[k]
        sub, in_ring = side_subtree(pred, a, b)
        if in_ring:
            ez_ring.append((a, b))
        else:
            ez_flip[k] = (a, b, sub)

    T = np.array(tup, int) if tup else np.zeros((0, 4), int)
    W = np.array(want, float) if want else np.zeros(0)
    EQ = np.array(ez_quad, int) if ez_quad else np.zeros((0, 4), int)
    EW = np.array(ez_want, float) if ez_want else np.zeros(0)
    _aq = aromatic_quads(pred) if w_arom > 0.0 else []
    AQ = np.array(_aq, int) if _aq else np.zeros((0, 4), int)

    n_alt = max([len(v) for v in per.values()] + [1])
    best, binfo = None, None
    for alt in range(n_alt):
        Xs = X0.copy()
        for k in wrong_chi:
            cands = per.get(k, [])
            if not cands:
                continue
            _, i, j, si_, sj_ = cands[min(alt, len(cands) - 1)]
            Xs = rigid_swap(Xs, keys[k], i, j, si_, sj_)
        for k, (a, b, sub) in ez_flip.items():
            Xs = flip_ez(Xs, a, b, sub)

        for w_c, w_e, it in ((w_chi_hi, w_ez_hi, maxiter),
                             (w_chi_lo, w_ez_lo, maxiter // 2)):
            en = _energy_factory(X0, T, W, EQ, EW, si, sd, fi, fl, P, tree,
                                 w_disp, w_stiff, w_far, w_prot, w_c, w_e, w_plan,
                                 2.0, ez_margin, prot_cut, AQ, w_arom)
            res = minimize(en, Xs.ravel(), jac=True, method="L-BFGS-B",
                           options={"maxiter": it, "maxfun": it * 2})
            Xs = res.x.reshape(-1, 3)
        X = Xs

        # `ok_*` count every satisfied centre/bond, including ones that were already
        # correct and were never touched. `fixed_*` count only the ones that were WRONG
        # on input and are right on output -- which is what "corrected" should mean, and
        # what the earlier logs mislabelled (they reported 1063/1063 "corrected" out of
        # 1063 evaluable centres, and 67 E/Z "corrected" from 33 inverted).
        ok_chi = int(np.sum([np.sign(signed_volume(X, tuples[c])) for c in keys]
                            == np.array(want))) if keys else 0
        ok_ez = int(np.sum([np.sign(ez_value(X, ez_quads_map[b])) for b in ez_keys]
                           == np.array(ez_want))) if ez_keys else 0
        fixed_chi = sum(1 for k in wrong_chi
                        if np.sign(signed_volume(X, tuples[keys[k]])) == want[k])
        fixed_ez = sum(1 for k in wrong_ez
                       if np.sign(ez_value(X, ez_quads_map[ez_keys[k]])) == ez_want[k])
        rm = float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1))))
        score = (-(ok_chi + ok_ez), rm)
        if binfo is None or score < binfo["_s"]:
            best, binfo = X, {"_s": score, "satisfied_total": ok_chi,
                              "ez_satisfied": ok_ez, "corrected_total": fixed_chi,
                              "ez_corrected": fixed_ez, "rmsd": rm,
                              "max_disp": float(np.max(np.linalg.norm(X - X0, axis=1)))}

    info = {k: v for k, v in binfo.items() if k != "_s"}
    info.update(centres=len(keys), inverted=len(wrong_chi), ring_constrained=ring,
                ez_bonds=len(ez_keys), ez_inverted=len(wrong_ez),
                ez_ring_constrained=ez_ring)
    return best, info


def main(out_dir="/home/claude/poses_repaired_v2",
         log_path="/home/claude/repair_log_v2.csv", w_arom=0.0):
    os.makedirs(out_dir, exist_ok=True)
    rows = []
    ids = sorted(f[:-4] for f in os.listdir("/home/claude/unimol_xdock_poses")
                 if f.endswith(".sdf"))
    for n, tid in enumerate(ids):
        pose_p = f"/home/claude/unimol_xdock_poses/{tid}.sdf"
        ref_p = f"{DATA}/{tid}/{tid}_ligand_start_conf.sdf"
        dst = f"{out_dir}/{tid}.sdf"

        pred, refH = load_pair(pose_p, ref_p)
        refm = Chem.MolFromMolFile(ref_p, sanitize=True, removeHs=False)
        if pred is None or refm is None or refH is None:
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="load_fail"))
            continue

        targets, inv, tup = inverted_centres(pred, refm, refH)
        quads = ez_quads(refm, refH)
        Xp = pred.GetConformer().GetPositions()
        Xr = refH.GetConformer().GetPositions()
        ez_t, ez_w = ({}, [])
        if quads and Xp.shape == Xr.shape:
            ez_t, ez_w = inverted_bonds(Xp, Xr, quads)

        if not inv and not ez_w:
            with open(pose_p, "rb") as a, open(dst, "wb") as b:
                b.write(a.read())
            rows.append(dict(PDB_CCD_ID=tid, status="noop", centres=len(targets),
                             inverted=0, ez_bonds=len(ez_t), ez_inverted=0,
                             rmsd=0.0, max_disp=0.0))
            continue

        centroid = Xp.mean(axis=0)
        prot = protein_atoms(f"{DATA}/{tid}/{tid}_protein.pdb", centroid)
        X, info = repair_pose_v2(pred, refH, targets, tup, ez_t, quads,
                                 protein_xyz=prot, w_arom=w_arom)
        write_pose(pred, X, dst)
        rows.append(dict(PDB_CCD_ID=tid, status="repaired",
                         centres=info["centres"], inverted=info["inverted"],
                         ez_bonds=info["ez_bonds"], ez_inverted=info["ez_inverted"],
                         ez_corrected=info["ez_corrected"],
                         rmsd=info["rmsd"], max_disp=info["max_disp"],
                         ring=len(info["ring_constrained"]),
                         ez_ring=len(info["ez_ring_constrained"]),
                         n_protein=len(prot)))
        if (n + 1) % 200 == 0:
            print(f"  {n+1}/{len(ids)}", flush=True)

    df = pd.DataFrame(rows)
    df.to_csv(log_path, index=False)
    print(df["status"].value_counts().to_string())
    r = df[df["status"] == "repaired"]
    print(f"\ntargets touched        : {len(r)}")
    print(f"  with wrong E/Z       : {int((r['ez_inverted'] > 0).sum())}")
    print(f"  median pose shift    : {r['rmsd'].median():.3f} A")
    print(f"wrote {len(os.listdir(out_dir))} poses to {out_dir}")


if __name__ == "__main__":
    main()
