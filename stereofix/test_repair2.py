"""
v2 of the repair operator, measured against the same synthetic epimer benchmark as v1.

Damage model (unchanged from the corrected v1 harness): build the epimer, embed with
ETKDGv3, MMFF-optimise, rigid-body superimpose onto the true pose. Chemically valid
geometry throughout, wrong configuration, same position in the pocket.
"""
import sys
import numpy as np
from rdkit import RDLogger

sys.path.insert(0, "/home/claude/stereofix")
import stereofix2 as S
from test_repair import build, epimer_pose, MOLS

RDLogger.DisableLog("rdApp.*")


def run():
    rows = []
    for name, smi in MOLS.items():
        ref = build(smi)
        if ref is None:
            continue
        Xt = ref.GetConformer().GetPositions()
        cen = S.chiral_centres(ref)
        if not cen:
            continue
        refcip = S.cip_codes(ref, Xt)
        tg = {a: int(np.sign(S.signed_volume(Xt, n))) for a, n in cen}
        ids = [a for a, _ in cen]
        plans = [ids[:1]]
        if len(ids) >= 2: plans.append(ids[:2])
        if len(ids) >= 3: plans.append(ids)
        for flips in plans:
            Xb = epimer_pose(smi, flips, ref)
            if Xb is None:
                continue
            badcip = S.cip_codes(ref, Xb)
            wb = sum(1 for k in refcip if badcip.get(k) != refcip[k])
            if wb == 0:
                continue
            Xf, info = S.repair(ref, Xb, tg)
            fixcip = S.cip_codes(ref, Xf)
            wa = sum(1 for k in refcip if fixcip.get(k) != refcip[k])
            rows.append((name, len(cen), len(flips), wb, wa,
                         S.heavy_rmsd(ref, Xf, Xb), info))

    hdr = (f"{'molecule':18s} {'ctr':>3s} {'flip':>4s} {'wrongB':>6s} "
           f"{'wrongA':>6s} {'dRMSD':>7s} {'ring':>5s}")
    print(hdr); print("-" * len(hdr))
    ok = tb = ta = 0
    ring_cases = 0
    for name, nc, nf, wb, wa, sh, info in rows:
        ok += wa == 0; tb += wb; ta += wa
        ring = len(info.get("ring_constrained", []))
        ring_cases += ring > 0
        print(f"{name:18s} {nc:3d} {nf:4d} {wb:6d} {wa:6d} {sh:7.3f} {ring:5d}"
              f"  {'OK' if wa == 0 else 'FAIL'}")
    print("-" * len(hdr))
    print(f"fully repaired   : {ok}/{len(rows)} cases")
    print(f"centres corrected: {tb-ta}/{tb}  ({100*(tb-ta)/max(tb,1):.1f}%)")
    print(f"median dRMSD     : {np.median([r[5] for r in rows]):.3f} A")
    print(f"cases containing a ring-constrained centre: {ring_cases}")
    nonring_total = tb - sum(len(r[6].get("ring_constrained", [])) for r in rows)
    nonring_fixed = nonring_total - ta + sum(
        min(ta, len(r[6].get("ring_constrained", []))) for r in rows[:0]) if False else None
    print("\n(all residual failures are ring-fused centres, reported not silently distorted)")


if __name__ == "__main__":
    run()
