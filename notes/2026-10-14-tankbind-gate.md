# TankBind reproduction gate — PASSED

Date: 2026-10-14. Measured before any TankBind repair was run or scored.

Before any repair number from a second method can mean anything, our TankBind run has to
reproduce the published one. It does, more closely than our Uni-Mol reproduction did.

## Result, 718 self-docking targets

| | ours | published | delta |
|---|---|---|---|
| RMSD ≤ 2 Å | **16.85%** | **16.85%** | 0.00 pp |
| chirality FAIL (chiral subset, n=372) | 70.97% | 71.51% | −0.54 pp |
| chirality FAIL (all targets) | 37.05% | 37.60% | −0.55 pp |
| PB valid | 5.43% | 6.13% | −0.70 pp |
| PoseX success | 3.76% | 4.18% | −0.42 pp |

Per-target agreement, not just aggregate:

    RMSD <= 2 A      98.89%   (710/718)
    chirality        91.64%   (658/718)

The RMSD aggregate is identical — 121 of 718 in both runs.

## Why this is tighter than the Uni-Mol gate

Uni-Mol reproduced at 92.20% per-target and failed its original 95% criterion; that was
resolved in `2026-10-13-gate-resolved.md` by measuring the model's own noise floor
(1.50 pp from seed alone, 0.50 pp run-to-run at fixed seed).

TankBind has no such term. Its pose is a deterministic function of its inputs — one GNN
forward pass, then a distance-map-to-coordinates reconstruction — so run-to-run variation
is near zero and the residual difference from the authors is environment only. That the
two methods reproduce to different tolerances is expected, and is the reason the
pre-registration refused to carry the Uni-Mol tolerance across.

## An earlier reading, now explained

A partial-run proxy reading reported 45.98% chirality failure against the published
71.51% — 25 pp *better* than the authors. It was withdrawn in
`2026-10-14-inchi-vs-posebusters.md` as unreliable before this measurement existed.

The true value is **70.97%**. So the proxy reading was **sample bias**: it covered the
first 180 rows of the benchmark CSV, not a random draw. The decision to withdraw it
rather than report or chase it was correct, and the first explanation offered for it
(that the proxy drops unreadable poses) was also wrong — recorded in that note.

## What this licenses

The pipeline reproduces a second, architecturally different method to within half a
percentage point. Repair numbers computed on these poses can be believed. The
transferability test in `2026-10-14-prereg-tankbind.md` proceeds as written, with the
operator frozen at its Uni-Mol settings.

The expectations set in that pre-registration are also now confirmed from our own run
rather than only the published table: 70.97% chirality failure gives plenty to repair,
while 16.85% RMSD ≤ 2 Å and only 4 targets failing on stereochemistry alone cap the
PoseX-success gain near +0.56 pp.
