"""
stereofix v2 -- post-hoc repair of ligand stereochemistry in a predicted pose.

v1 corrected 25/34 inverted centres (73.5%), below the 80% pre-registered bar. Nearly
every failure left exactly ONE centre wrong, i.e. the optimiser reached a partial solution
and stalled. Three changes here, in order of expected effect:

1. **Subtree-reflection seeding.** v1 seeded by exchanging the coordinates of the two
   lightest substituents, which breaks their bond lengths (a carbon lands at a hydrogen's
   distance) and leaves the optimiser repairing damage instead of inverting a centre.
   v2 swaps the *directions* of two substituents while preserving each one's own bond
   length, and rigidly carries each substituent's whole subtree along. Bond lengths are
   exact by construction and the seed lands in the correct chiral basin.

2. **Multi-start.** All six substituent pairs at a centre are candidate swaps. v2 tries the
   cheapest few and keeps the solution that satisfies every constraint with the least
   displacement, instead of committing to one guess.

3. **Two-stage schedule.** Chirality weight high until all signs are correct, then lowered
   so the second pass can minimise displacement without losing the inversion.

Ring-fused centres are detected rather than attempted blindly: if every substituent pair
at a centre is connected through a ring, no rigid subtree swap exists and the centre is
reported as `ring_constrained` instead of being silently distorted.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from scipy.optimize import minimize
from scipy.spatial.distance import pdist, squareform


# --------------------------------------------------------------------------- topology

def chiral_centres(mol):
    out = []
    for atom in mol.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_UNSPECIFIED:
            continue
        nbrs = [n.GetIdx() for n in atom.GetNeighbors()]
        if len(nbrs) == 4:
            out.append((atom.GetIdx(), tuple(nbrs)))
    return out


def signed_volume(X, nbrs):
    a, b, c, d = (X[i] for i in nbrs)
    return float(np.dot(a - d, np.cross(b - d, c - d)))


def subtree(mol, centre, start):
    """Atoms reachable from `start` without passing through `centre`.

    Returns (atoms, blocked). `blocked` is True when the walk reaches another neighbour of
    `centre`, meaning start and that neighbour sit in a common ring: no rigid swap of the
    two exists, because moving one drags the other.
    """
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


def swap_pairs(mol, centre, nbrs):
    """Candidate substituent pairs for a rigid swap, cheapest (smallest subtrees) first."""
    info = {}
    for i in nbrs:
        atoms, blocked = subtree(mol, centre, i)
        info[i] = (atoms, blocked)
    cands = []
    for a in range(4):
        for b in range(a + 1, 4):
            i, j = nbrs[a], nbrs[b]
            si, bi = info[i]
            sj, bj = info[j]
            if bi or bj or (si & sj):
                continue                      # ring-coupled: no rigid swap exists
            cands.append((len(si) + len(sj), i, j, si, sj))
    cands.sort(key=lambda t: t[0])
    return cands


# ------------------------------------------------------------------------ seeding

def rigid_swap(X, centre, i, j, sub_i, sub_j):
    """Exchange the directions of substituents i and j about `centre`, carrying each
    subtree rigidly.Each bond length is preserved exactly."""
    X = X.copy()
    c = X[centre]
    vi, vj = X[i] - c, X[j] - c
    ri, rj = np.linalg.norm(vi), np.linalg.norm(vj)
    ui, uj = vi / ri, vj / rj

    def rot_between(u, v):
        """Rotation matrix taking unit vector u onto unit vector v."""
        w = np.cross(u, v)
        s = np.linalg.norm(w)
        if s < 1e-9:
            return np.eye(3) if np.dot(u, v) > 0 else -np.eye(3)
        K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]]) / s
        ang = np.arctan2(s, float(np.dot(u, v)))
        return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)

    Ri = rot_between(ui, uj)   # subtree i swings onto j's direction
    Rj = rot_between(uj, ui)
    for a in sub_i:
        X[a] = c + Ri @ (X[a] - c)
    for a in sub_j:
        X[a] = c + Rj @ (X[a] - c)
    return X


# ------------------------------------------------------------------------ restraints

def restraint_pairs(mol, X0, nonbonded_cutoff=5.0):
    n = mol.GetNumAtoms()
    bonded = set()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bonded.add((min(i, j), max(i, j)))
    adj = {i: set() for i in range(n)}
    for i, j in bonded:
        adj[i].add(j); adj[j].add(i)
    angle = set()
    for k in range(n):
        nb = sorted(adj[k])
        for a_ in range(len(nb)):
            for b_ in range(a_ + 1, len(nb)):
                i, j = nb[a_], nb[b_]
                p = (min(i, j), max(i, j))
                if p not in bonded:
                    angle.add(p)
    stiff = sorted(bonded | angle)
    si = np.array(stiff, dtype=int) if stiff else np.zeros((0, 2), int)
    sd = (np.linalg.norm(X0[si[:, 0]] - X0[si[:, 1]], axis=1) if len(si) else np.zeros(0))

    dm = Chem.GetDistanceMatrix(mol)
    D0 = squareform(pdist(X0))
    far = [(i, j) for i in range(n) for j in range(i + 1, n)
           if dm[i, j] > 3 and D0[i, j] < nonbonded_cutoff]
    fi = np.array(far, dtype=int) if far else np.zeros((0, 2), int)
    fl = (np.minimum(D0[fi[:, 0], fi[:, 1]], 2.7) if len(fi) else np.zeros(0))
    return si, sd, fi, fl


# --------------------------------------------------------------------------- optimise

def _minimise(X_seed, X_ref, centres, want, si, sd, fi, fl,
              w_disp, w_stiff, w_far, w_chi, v_margin, maxiter):
    nbr_idx = np.array([n for _, n in centres], dtype=int)

    def energy(flat):
        X = flat.reshape(-1, 3)
        g = np.zeros_like(X)
        d = X - X_ref
        e = w_disp * float(np.sum(d * d)); g += 2.0 * w_disp * d

        if len(si):
            v = X[si[:, 0]] - X[si[:, 1]]
            r = np.linalg.norm(v, axis=1); diff = r - sd
            e += w_stiff * float(np.sum(diff ** 2))
            c = (2.0 * w_stiff * diff / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, si[:, 0], c); np.add.at(g, si[:, 1], -c)

        if len(fi):
            v = X[fi[:, 0]] - X[fi[:, 1]]
            r = np.linalg.norm(v, axis=1); viol = np.maximum(0.0, fl - r)
            e += w_far * float(np.sum(viol ** 2))
            c = (-2.0 * w_far * viol / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, fi[:, 0], c); np.add.at(g, fi[:, 1], -c)

        for k in range(len(centres)):
            i0, i1, i2, i3 = nbr_idx[k]
            u = X[i0] - X[i3]; v2 = X[i1] - X[i3]; w2 = X[i2] - X[i3]
            cr = np.cross(v2, w2)
            V = float(np.dot(u, cr)); s = want[k]
            viol = v_margin - s * V
            if viol > 0:
                e += w_chi * viol ** 2
                f = -2.0 * w_chi * viol * s
                dV_da = cr
                dV_db = np.cross(w2, u)
                dV_dc = np.cross(u, v2)
                g[i0] += f * dV_da; g[i1] += f * dV_db; g[i2] += f * dV_dc
                g[i3] += -f * (dV_da + dV_db + dV_dc)
        return e, g.ravel()

    res = minimize(energy, X_seed.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "maxfun": maxiter * 2})
    return res.x.reshape(-1, 3)


def repair(mol, X0, targets, *, w_disp=1.0, w_stiff=60.0, w_far=40.0,
           w_chi_hi=400.0, w_chi_lo=120.0, v_margin=3.0,
           maxiter=600, max_starts=4):
    """Repair stereochemistry in `X0`. `targets` maps centre index -> desired volume sign."""
    X0 = np.asarray(X0, float)
    centres = [(a, n) for a, n in chiral_centres(mol) if a in targets]
    if not centres:
        return X0.copy(), {"note": "no evaluable centres", "corrected": 0, "centres": 0}
    want = np.array([targets[a] for a, _ in centres], float)
    si, sd, fi, fl = restraint_pairs(mol, X0)

    wrong = [k for k in range(len(centres))
             if np.sign(signed_volume(X0, centres[k][1])) != want[k]]
    ring_blocked = []

    # build seeds: one per combination of per-centre swaps (greedy, capped)
    seeds, labels = [], []
    per_centre = {}
    for k in wrong:
        a, nbrs = centres[k]
        cands = swap_pairs(mol, a, nbrs)
        if not cands:
            ring_blocked.append(a)
        per_centre[k] = cands[:max_starts]

    n_alt = max((len(v) for v in per_centre.values()), default=0)
    for alt in range(max(1, n_alt)):
        Xs = X0.copy()
        used = []
        for k in wrong:
            cands = per_centre.get(k, [])
            if not cands:
                continue
            _, i, j, si_, sj_ = cands[min(alt, len(cands) - 1)]
            Xs = rigid_swap(Xs, centres[k][0], i, j, si_, sj_)
            used.append((centres[k][0], i, j))
        seeds.append(Xs); labels.append(used)

    best, best_info = None, None
    for Xs, lab in zip(seeds, labels):
        X = _minimise(Xs, X0, centres, want, si, sd, fi, fl,
                      w_disp, w_stiff, w_far, w_chi_hi, v_margin, maxiter)
        X = _minimise(X, X0, centres, want, si, sd, fi, fl,
                      w_disp, w_stiff, w_far, w_chi_lo, v_margin, maxiter // 2)
        got = np.sign(np.array([signed_volume(X, n) for _, n in centres]))
        ok = int(np.sum(got == want))
        rmsd = float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1))))
        score = (-ok, rmsd)
        if best_info is None or score < best_info["score"]:
            best = X
            best_info = {"score": score, "corrected": ok, "rmsd_all": rmsd,
                         "max_disp": float(np.max(np.linalg.norm(X - X0, axis=1))),
                         "seed": lab}

    info = {k: v for k, v in best_info.items() if k != "score"}
    info.update(centres=len(centres), starts=len(seeds),
                ring_constrained=ring_blocked)
    return best, info


# ----------------------------------------------------------------------------- helpers

def heavy_rmsd(mol, A, B):
    h = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    return float(np.sqrt(np.mean(np.sum((A[h] - B[h]) ** 2, axis=1))))


def cip_codes(mol, X):
    m = Chem.Mol(mol)
    conf = m.GetConformer()
    for i in range(m.GetNumAtoms()):
        conf.SetAtomPosition(i, X[i].tolist())
    Chem.AssignStereochemistryFrom3D(m)
    return {a.GetIdx(): a.GetPropsAsDict().get("_CIPCode")
            for a in m.GetAtoms() if a.HasProp("_CIPCode")}
