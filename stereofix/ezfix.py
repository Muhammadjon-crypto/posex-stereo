"""
Double-bond (E/Z) stereochemistry: detection, a differentiable constraint, and seeding.

The repair operator handled tetrahedral centres only. Double-bond configuration is the
other half of ligand stereochemistry and PoseBusters checks it separately
(double_bond_stereochemistry), so a tool that claims to repair stereochemistry and
silently ignores E/Z is incomplete. In the repaired self-docking set it is the sole
cause of failure on 4 correctly-placed targets and fails on 9 overall.

The constraint
--------------
For a double bond a=b with a reference substituent s_a on a and s_b on b, configuration
is "are s_a and s_b on the same side of the bond axis". Write

    v = X[b] - X[a]        the bond axis
    u = X[s_a] - X[a]
    w = X[s_b] - X[b]

and take

    f = (v x u) . (v x w)

Both cross products are perpendicular to the axis, so f > 0 means the substituents are
on the same side (cis across this pair) and f < 0 means opposite. Only the SIGN is ever
compared, between the reference conformer and the pose, using the same atom quadruple --
so no E/Z labelling convention is needed anywhere and CIP priority never enters.

Using the Lagrange identity

    (v x u) . (v x w) = (v.v)(u.w) - (v.w)(u.v)

makes the gradient straightforward, which matters because the optimiser needs it in
closed form. The derivatives are verified against finite differences in gradient_check().

Seeding
-------
A wrong E/Z cannot be reached by local minimisation: it needs a 180 degree rotation of
everything on one side of the double bond, about the bond axis. That is the exact analogue
of the subtree reflection used for tetrahedral centres, and like it, it preserves every
bond length and every bond angle exactly, because it is a rigid rotation of a subtree
about an axis through its attachment point.

A double bond inside a ring has no such rotation -- turning one side drags the other --
so those are detected and reported rather than distorted.
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem


STEREO_DEFINED = (Chem.BondStereo.STEREOE, Chem.BondStereo.STEREOZ,
                  Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOTRANS)


# ------------------------------------------------------------------ detection

def ez_quads(mol_with_h, mol_heavy):
    """Double bonds to constrain, as {(a,b): (a, b, s_a, s_b)} over heavy-atom indices.

    Taken from the hydrogen-bearing reference, where RDKit can perceive double-bond
    stereo, then expressed over heavy indices. A substituent that is only a hydrogen
    cannot be used, because the pose carries no hydrogens; such a bond is skipped rather
    than guessed at.
    """
    m = Chem.Mol(mol_with_h)
    try:
        Chem.AssignStereochemistryFrom3D(m)
    except Exception:
        return {}
    heavy_order = [a.GetIdx() for a in m.GetAtoms() if a.GetAtomicNum() > 1]
    h2heavy = {h: k for k, h in enumerate(heavy_order)}

    out = {}
    for b in m.GetBonds():
        if b.GetBondType() != Chem.BondType.DOUBLE:
            continue
        if b.GetStereo() not in STEREO_DEFINED:
            continue
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i not in h2heavy or j not in h2heavy:
            continue
        # a heavy substituent on each end, excluding the partner atom
        def pick(end, other):
            for n in m.GetAtomWithIdx(end).GetNeighbors():
                if n.GetIdx() != other and n.GetAtomicNum() > 1 and n.GetIdx() in h2heavy:
                    return h2heavy[n.GetIdx()]
            return None
        sa, sb = pick(i, j), pick(j, i)
        if sa is None or sb is None:
            continue
        out[(h2heavy[i], h2heavy[j])] = (h2heavy[i], h2heavy[j], sa, sb)
    return out


def ez_value(X, q):
    """f = (v x u) . (v x w). Sign is the configuration; magnitude is not meaningful."""
    a, b, sa, sb = q
    v = X[b] - X[a]
    u = X[sa] - X[a]
    w = X[sb] - X[b]
    return float(np.dot(v, v) * np.dot(u, w) - np.dot(v, w) * np.dot(u, v))


def ez_grad(X, q):
    """Analytic gradient of ez_value with respect to the four atoms, as a dict."""
    a, b, sa, sb = q
    v = X[b] - X[a]
    u = X[sa] - X[a]
    w = X[sb] - X[b]
    vv, uw, vw, uv = np.dot(v, v), np.dot(u, w), np.dot(v, w), np.dot(u, v)
    df_dv = 2.0 * v * uw - w * uv - u * vw
    df_du = vv * w - vw * v
    df_dw = vv * u - uv * v
    # v = X[b]-X[a];  u = X[sa]-X[a];  w = X[sb]-X[b]
    g = {a: -df_dv - df_du,
         b: df_dv - df_dw,
         sa: df_du,
         sb: df_dw}
    return g


def inverted_bonds(pred_X, ref_X, quads):
    """{bond: desired sign} and the list of bonds whose sign is wrong in the pose."""
    targets, wrong = {}, []
    for key, q in quads.items():
        sr = np.sign(ez_value(ref_X, q))
        if sr == 0:
            continue
        targets[key] = int(sr)
        if np.sign(ez_value(pred_X, q)) != sr:
            wrong.append(key)
    return targets, wrong


# -------------------------------------------------------------------- seeding

def side_subtree(mol, a, b):
    """Atoms reachable from b without crossing the a=b bond.

    Returns (atoms, in_ring). in_ring is True when the walk comes back to a, which means
    the double bond is in a ring and no rigid rotation of one side exists.
    """
    seen, stack, ring = {b}, [b], False
    while stack:
        cur = stack.pop()
        for nb in mol.GetAtomWithIdx(cur).GetNeighbors():
            k = nb.GetIdx()
            if k == a and cur != b:
                ring = True
            if k == a or k in seen:
                continue
            seen.add(k)
            stack.append(k)
    return seen, ring


def flip_ez(X, a, b, subtree):
    """Rotate `subtree` by 180 degrees about the a-b axis. Exact rigid motion."""
    X = X.copy()
    axis = X[b] - X[a]
    n = np.linalg.norm(axis)
    if n < 1e-9:
        return X
    k = axis / n
    # Rodrigues at theta = pi reduces to  x' -> 2 (x.k) k - x  about the axis origin
    for i in subtree:
        if i == b:
            continue
        d = X[i] - X[a]
        X[i] = X[a] + 2.0 * np.dot(d, k) * k - d
    return X


# ------------------------------------------------------------------ self-test

def gradient_check(seed=0, n=200, tol=1e-6):
    """Compare the analytic gradient against central finite differences.

    A wrong analytic gradient does not crash -- it quietly produces a worse optimum, which
    is the kind of defect that survives all the way into a result table. So it is checked
    rather than trusted.
    """
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n):
        X = rng.normal(size=(6, 3))
        q = (0, 1, 2, 3)
        g = ez_grad(X, q)
        for atom in q:
            for d in range(3):
                h = 1e-6
                Xp = X.copy(); Xp[atom, d] += h
                Xm = X.copy(); Xm[atom, d] -= h
                num = (ez_value(Xp, q) - ez_value(Xm, q)) / (2 * h)
                err = abs(num - g[atom][d]) / max(1.0, abs(num))
                worst = max(worst, err)
    return worst, worst < tol


if __name__ == "__main__":
    worst, ok = gradient_check()
    print(f"analytic vs finite-difference gradient, worst relative error: {worst:.2e}")
    print("PASS" if ok else "FAIL")
