"""
stereofix -- post-hoc repair of ligand stereochemistry in a predicted pose.

Takes a predicted ligand pose whose tetrahedral stereocentres may be inverted, plus
the reference molecule whose stereochemistry is known (the docking input), and returns
coordinates with the stereochemistry corrected and the pose otherwise preserved.

Formulation
-----------
    minimise   w_d * sum_i ||x_i - x_i^0||^2            (stay on the predicted pose)
    subject to sign(V_s) == sign(V_s^ref)  for every tetrahedral stereocentre s
               local geometry preserved

V_s is the signed chiral volume at stereocentre s:

    V = (a - d) . [ (b - d) x (c - d) ]

for the four substituents a,b,c,d in canonical (RDKit) neighbour order. Its sign is the
handedness. Constraints enter as penalties and the whole thing is solved with L-BFGS-B
on the Cartesian coordinates.

Local geometry is restrained to the PREDICTED pose's own 1-2 and 1-3 distances, not to
an idealised conformer. That matters: the goal is to change handedness and nothing else,
so the reference for "unchanged" is the model's own output.

No access to the model that produced the pose is required.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms  # noqa: F401
from scipy.optimize import minimize
from scipy.spatial.distance import pdist, squareform


# --------------------------------------------------------------------------- geometry

def chiral_centres(mol):
    """Tetrahedral stereocentres as (atom_idx, (n0, n1, n2, n3)).

    Only centres with four distinct neighbours (counting explicit H) are returned;
    a centre with an implicit H cannot have its volume evaluated from coordinates.
    """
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


def volumes(X, centres):
    return np.array([signed_volume(X, n) for _, n in centres])


# ------------------------------------------------------------------------- restraints

def restraint_pairs(mol, X0, nonbonded_cutoff=5.0):
    """1-2 and 1-3 pairs with their target distances taken from the predicted pose,
    plus intramolecular non-bonded pairs that must not collapse."""
    n = mol.GetNumAtoms()
    bonded = set()
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bonded.add((min(i, j), max(i, j)))

    # 1-3 pairs through a shared neighbour
    adj = {i: set() for i in range(n)}
    for i, j in bonded:
        adj[i].add(j)
        adj[j].add(i)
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
    stiff_idx = np.array(stiff, dtype=int) if stiff else np.zeros((0, 2), int)
    stiff_d0 = (np.linalg.norm(X0[stiff_idx[:, 0]] - X0[stiff_idx[:, 1]], axis=1)
                if len(stiff_idx) else np.zeros(0))

    # non-bonded: everything further than 3 bonds apart, currently non-clashing
    dm = Chem.GetDistanceMatrix(mol)
    far = []
    D0 = squareform(pdist(X0))
    for i in range(n):
        for j in range(i + 1, n):
            if dm[i, j] > 3 and D0[i, j] < nonbonded_cutoff:
                far.append((i, j))
    far_idx = np.array(far, dtype=int) if far else np.zeros((0, 2), int)
    far_lb = (np.minimum(D0[far_idx[:, 0], far_idx[:, 1]], 2.7)
              if len(far_idx) else np.zeros(0))
    return stiff_idx, stiff_d0, far_idx, far_lb


# ------------------------------------------------------------------------------ repair

def repair(mol, X0, targets, *, w_disp=1.0, w_stiff=60.0, w_far=40.0,
           w_chi=250.0, v_margin=0.35, protein_xyz=None, w_prot=40.0,
           prot_cutoff=2.9, maxiter=800, seed_kick=0.25):
    """Return repaired coordinates.

    targets : dict {centre_atom_idx: desired_sign (+1/-1)}
    v_margin: chiral volume must reach at least this magnitude with the right sign,
              so a centre is not "fixed" by being driven flat.
    """
    X0 = np.asarray(X0, float)
    centres = [(a, n) for a, n in chiral_centres(mol) if a in targets]
    if not centres:
        return X0.copy(), {"note": "no evaluable centres"}
    want = np.array([targets[a] for a, _ in centres], float)
    nbr_idx = np.array([n for _, n in centres], dtype=int)

    stiff_idx, stiff_d0, far_idx, far_lb = restraint_pairs(mol, X0)

    # Seed: nudge the inverted centres' substituents off the current geometry so the
    # optimiser has a descent direction out of the wrong-handed basin.
    rng = np.random.default_rng(0)
    Xs = X0.copy()
    for k, (a, nbrs) in enumerate(centres):
        if np.sign(signed_volume(X0, nbrs)) != want[k]:
            # push the two lightest substituents toward swapping
            order = sorted(nbrs, key=lambda i: (mol.GetAtomWithIdx(int(i)).GetMass(),
                                                len(Chem.GetDistanceMatrix(mol)[i])))
            i, j = order[0], order[1]
            mid = 0.5 * (Xs[i] + Xs[j])
            Xs[i], Xs[j] = mid + (Xs[j] - mid) * 0.9, mid + (Xs[i] - mid) * 0.9
    Xs += rng.normal(0, seed_kick * 0.1, Xs.shape)

    P = np.asarray(protein_xyz, float) if protein_xyz is not None else None

    def energy(flat):
        X = flat.reshape(-1, 3)
        g = np.zeros_like(X)

        d = X - X0
        e = w_disp * float(np.sum(d * d))
        g += 2.0 * w_disp * d

        if len(stiff_idx):
            v = X[stiff_idx[:, 0]] - X[stiff_idx[:, 1]]
            r = np.linalg.norm(v, axis=1)
            diff = r - stiff_d0
            e += w_stiff * float(np.sum(diff ** 2))
            c = (2.0 * w_stiff * diff / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, stiff_idx[:, 0], c)
            np.add.at(g, stiff_idx[:, 1], -c)

        if len(far_idx):
            v = X[far_idx[:, 0]] - X[far_idx[:, 1]]
            r = np.linalg.norm(v, axis=1)
            viol = np.maximum(0.0, far_lb - r)
            e += w_far * float(np.sum(viol ** 2))
            c = (-2.0 * w_far * viol / np.maximum(r, 1e-9))[:, None] * v
            np.add.at(g, far_idx[:, 0], c)
            np.add.at(g, far_idx[:, 1], -c)

        if P is not None:
            from scipy.spatial import cKDTree
            tree = energy._tree
            pairs = tree.query_ball_point(X, prot_cutoff)
            for li, plist in enumerate(pairs):
                for pi in plist:
                    v = X[li] - P[pi]
                    r = float(np.linalg.norm(v))
                    if r < prot_cutoff and r > 1e-9:
                        viol = prot_cutoff - r
                        e += w_prot * viol ** 2
                        g[li] += -2.0 * w_prot * viol * v / r

        # chiral volume: want sign(V) == want, |V| >= v_margin
        for k in range(len(centres)):
            i0, i1, i2, i3 = nbr_idx[k]
            a, b, c_, d_ = X[i0], X[i1], X[i2], X[i3]
            u, v2, w2 = a - d_, b - d_, c_ - d_
            cr = np.cross(v2, w2)
            V = float(np.dot(u, cr))
            s = want[k]
            viol = v_margin - s * V
            if viol > 0:
                e += w_chi * viol ** 2
                f = -2.0 * w_chi * viol * s
                dV_da = cr
                dV_db = np.cross(w2, u)
                dV_dc = np.cross(u, v2)
                g[i0] += f * dV_da
                g[i1] += f * dV_db
                g[i2] += f * dV_dc
                g[i3] += -f * (dV_da + dV_db + dV_dc)
        return e, g.ravel()

    if P is not None:
        from scipy.spatial import cKDTree
        energy._tree = cKDTree(P)

    res = minimize(energy, Xs.ravel(), jac=True, method="L-BFGS-B",
                   options={"maxiter": maxiter, "maxfun": maxiter * 2})
    X = res.x.reshape(-1, 3)

    got = np.sign(volumes(X, centres))
    info = {
        "converged": bool(res.success),
        "centres": len(centres),
        "corrected": int(np.sum(got == want)),
        "rmsd_all": float(np.sqrt(np.mean(np.sum((X - X0) ** 2, axis=1)))),
        "max_disp": float(np.max(np.linalg.norm(X - X0, axis=1))),
    }
    return X, info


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
