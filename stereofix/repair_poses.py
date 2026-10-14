"""
Apply the stereochemistry repair operator to real predicted poses, in the pocket.

Differences from the synthetic benchmark:

* Poses are heavy-atom only, so a stereocentre bearing a hydrogen has three visible
  neighbours. Handled by using the centre atom as the fourth vertex of the determinant
  (see posedetect); swapping any two of the three real substituents still inverts it.
* The protein is present. Heavy atoms of the receptor within a cutoff of the ligand are
  loaded and enter the objective as a one-sided clash penalty, so a repair cannot buy
  correct chirality by pushing the ligand into the protein.
* Stereochemistry targets come from the ligand the method was GIVEN to dock, never from
  the crystal pose.

Only carbon stereocentres are touched. RDKit assigns CIP codes to phosphate phosphorus
from the bond orders in the file, but its oxygens are equivalent by resonance and InChI
does not record the centre; measured against PoseBusters, 21 of 26 spurious detections
were phosphorus.
"""
from __future__ import annotations

import os
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem  # noqa: F401
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

from posedetect import load_pair, inverted_centres, signed_volume


# ------------------------------------------------------------------------ receptor

def protein_atoms(pdb_path, centre, radius=12.0):
    """Heavy-atom coordinates of the receptor within `radius` of the ligand centroid."""
    if not os.path.exists(pdb_path):
        return np.zeros((0, 3))
    xs = []
    with open(pdb_path) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            el = line[76:78].strip() or line[12:16].strip()[:1]
            if el.upper().startswith("H"):
                continue
            try:
                xs.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            except ValueError:
                continue
    if not xs:
        return np.zeros((0, 3))
    P = np.asarray(xs, float)
    d = np.linalg.norm(P - centre, axis=1)
    return P[d < radius]


# ---------------------------------------------------------------------- topology

def subtree(mol, centre, start):
    nbrs = {n.GetIdx() for n in mol.GetAtomWithIdx(centre).GetNeighbors()}
    seen, stack, blocked = {start}, [start], False
    while stack:
        cur = stack.pop()
        for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
            j = nb.GetIdx()
            if j == centre or j in seen:
                continue
            if j in nbrs:
                blocked = True
            seen.add(j)
            stack.append(j)
    return seen, blocked


def swap_pairs(mol, centre, real_nbrs):
    info = {i: subtree(mol, centre, i) for i in real_nbrs}
    out = []
    for a in range(len(real_nbrs)):
        for b in range(a + 1, len(real_nbrs)):
            i, j = real_nbrs[a], real_nbrs[b]
            si, bi = info[i]
            sj, bj = info[j]
            if bi or bj or (si & sj):
                continue
            out.append((len(si) + len(sj), i, j, si, sj))
    out.sort(key=lambda t: t[0])
    return out


def rigid_swap(X, centre, i, j, sub_i, sub_j):
    X = X.copy()
    c = X[centre]
    vi, vj = X[i] - c, X[j] - c
    ri, rj = np.linalg.norm(vi), np.linalg.norm(vj)
    if ri < 1e-6 or rj < 1e-6:
        return X
    ui, uj = vi / ri, vj / rj

    def rot(u, v):
        w = np.cross(u, v)
        s = np.linalg.norm(w)
        if s < 1e-9:
            return np.eye(3) if float(np.dot(u, v)) > 0 else -np.eye(3)
        K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]]) / s
        ang = np.arctan2(s, float(np.dot(u, v)))
        return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)

    Ri, Rj = rot(ui, uj), rot(uj, ui)
    for a in sub_i:
        X[a] = c + Ri @ (X[a] - c)
    for a in sub_j:
        X[a] = c + Rj @ (X[a] - c)
    return X


def restraints(mol, X0, cutoff=5.0):
    n = mol.GetNumAtoms()
    bonded = set()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bonded.add((min(i, j), max(i, j)))
    adj = {i: set() for i in range(n)}
    for i, j in bonded:
        adj[i].add(j); adj[j].add(i)
    ang = set()
    for k in range(n):
        nb = sorted(adj[k])
        for a_ in range(len(nb)):
            for b_ in range(a_ + 1, len(nb)):
                i, j = nb[a_], nb[b_]
                p = (min(i, j), max(i, j))
                if p not in bonded:
                    ang.add(p)
    stiff = sorted(bonded | ang)
    si = np.array(stiff, int) if stiff else np.zeros((0, 2), int)
    sd = np.linalg.norm(X0[si[:, 0]] - X0[si[:, 1]], axis=1) if len(si) else np.zeros(0)

    dm = Chem.GetDistanceMatrix(mol)
    D0 = squareform(pdist(X0))
    far = [(i, j) for i in range(n) for j in range(i + 1, n)
           if dm[i, j] > 3 and D0[i, j] < cutoff]
    fi = np.array(far, int) if far else np.zeros((0, 2), int)
    fl = np.minimum(D0[fi[:, 0], fi[:, 1]], 2.7) if len(fi) else np.zeros(0)
    return si, sd, fi, fl


# --------------------------------------------------------------------- optimiser

def _minimise(Xs, Xref, tuples, want, si, sd, fi, fl, P, tree,
              w_disp, w_stiff, w_far, w_prot, w_chi, v_margin, prot_cut, maxiter):
    T = np.array(tuples, int)
    W = np.array(want, float)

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
        return e, g.ravel()

    res = minimize(energy, Xs.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "maxfun": maxiter * 2})
    return res.x.reshape(-1, 3)


def repair_pose(pred, ref_heavy, targets, tuples, protein_xyz=None,
                w_disp=1.0, w_stiff=60.0, w_far=40.0, w_prot=60.0,
                w_chi_hi=400.0, w_chi_lo=120.0, prot_cut=3.0,
                maxiter=600, max_starts=3):
    """Return (X_repaired, info). Only centres whose sign is wrong are seeded."""
    X0 = pred.GetConformer().GetPositions()
    keys = sorted(targets)
    tup = [tuples[c] for c in keys]
    want = [targets[c] for c in keys]
    wrong = [k for k, c in enumerate(keys)
             if np.sign(signed_volume(X0, tuples[c])) != targets[c]]
    if not wrong:
        return X0.copy(), {"inverted": 0, "corrected": 0, "centres": len(keys),
                           "rmsd": 0.0, "ring_constrained": []}

    si, sd, fi, fl = restraints(pred, X0)
    P = protein_xyz if protein_xyz is not None and len(protein_xyz) else None
    tree = cKDTree(P) if P is not None else None

    per, ring = {}, []
    for k in wrong:
        c = keys[k]
        real = [i for i in tuples[c] if i != c]
        cands = swap_pairs(pred, c, real)
        if not cands:
            ring.append(c)
        per[k] = cands[:max_starts]

    n_alt = max((len(v) for v in per.values()), default=1)
    best, binfo = None, None
    for alt in range(max(1, n_alt)):
        Xs = X0.copy()
        for k in wrong:
            cands = per.get(k, [])
            if not cands:
                continue
            _, i, j, si_, sj_ = cands[min(alt, len(cands) - 1)]
            Xs = rigid_swap(Xs, keys[k], i, j, si_, sj_)
        X = _minimise(Xs, X0, tup, want, si, sd, fi, fl, P, tree,
                      w_disp, w_stiff, w_far, w_prot, w_chi_hi, 2.0, prot_cut, maxiter)
        X = _minimise(X, X0, tup, want, si, sd, fi, fl, P, tree,
                      w_disp, w_stiff, w_far, w_prot, w_chi_lo, 2.0, prot_cut, maxiter // 2)
        got = np.array([np.sign(signed_volume(X, tuples[c])) for c in keys])
        ok = int(np.sum(got == np.array(want)))
        rm = float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1))))
        score = (-ok, rm)
        if binfo is None or score < binfo["_s"]:
            best, binfo = X, {"_s": score, "corrected_total": ok, "rmsd": rm,
                              "max_disp": float(np.max(np.linalg.norm(X - X0, axis=1)))}

    info = {k: v for k, v in binfo.items() if k != "_s"}
    info.update(centres=len(keys), inverted=len(wrong), ring_constrained=ring,
                still_wrong=len(keys) - info["corrected_total"])
    return best, info


def write_pose(template_mol, X, path):
    """Write the pose, preserving the input molecule exactly except for coordinates.

    Kekulisation is disabled: a number of PoseX ligands cannot be kekulised by RDKit, and
    PoseX's own extractor carries the same special case. Failing to write them would
    silently drop targets from the comparison.

    NOTE: this unchecked writer produced the committed Uni-Mol results. It can emit a file
    RDKit will not read back (aromatic bond type 4), which cost 50 TankBind targets before
    it was caught. New work should use `write_pose_checked`. It is left as-is so the
    Uni-Mol numbers stay exactly reproducible from the code that produced them; the
    Uni-Mol poses it wrote are unaffected, because the 133 unreadable poses in that set
    are unreadable in Uni-Mol's raw output too and were not introduced here.
    """
    m = Chem.Mol(template_mol)
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in X[i]])
    w = Chem.SDWriter(path)
    w.SetKekulize(False)
    try:
        w.write(m)
    finally:
        w.close()


def write_pose_checked(template_mol, X, path, require_loadable=True):
    """Write the pose and verify the FILE reloads, not just the in-memory molecule.

    Returns (ok, mode). Tries kekulised output first and falls back to aromatic, keeping
    whichever RDKit can read back with sanitisation.

    This exists because `write_pose` silently produced 50 unreadable TankBind poses out of
    718, none of which were unreadable before repair. PoseX's unimol extractor happens to
    carry a no-sanitize fallback, so Uni-Mol survived it; the tankbind extractor does not,
    and one unreadable molecule crashed the alignment stage outright, leaving 28 of 718
    targets scored and an apparent "RMSD 0.70%" that was pure artefact.

    Same lesson as topofix: validate the artefact the next tool will read, not the object
    in memory. That is twice now, so the check lives in the writer rather than in a caller.
    """
    m = Chem.Mol(template_mol)
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in X[i]])

    for kek in (True, False):
        try:
            w = Chem.SDWriter(path)
            w.SetKekulize(kek)
            try:
                w.write(m)
            finally:
                w.close()
        except Exception:
            continue
        if not require_loadable:
            return True, ("kekulised" if kek else "aromatic")
        if Chem.MolFromMolFile(path) is not None:
            return True, ("kekulised" if kek else "aromatic")
    # Nothing readable could be produced. Report it rather than leaving a file that will
    # crash a downstream tool; the caller decides whether to fall back to the input pose.
    return False, "unreadable"
