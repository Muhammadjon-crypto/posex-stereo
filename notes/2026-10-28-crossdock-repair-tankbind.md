# Cross-docking repair, TankBind: the mechanism transfers. One criterion fails.

Date: 2026-10-28. Pre-registration: `notes/2026-10-16-prereg-crossdock.md`, committed
2026-10-16 before any cross-docking pose was scored. Subset sha256 re-verified at scoring
time against the recorded value: matches.

Operator frozen at its Uni-Mol self-docking settings. No weight, margin or cutoff was
retuned for cross-docking; retuning would have made this a second fit rather than a test
of whether the self-docking operator transfers.

## Result, n = 299 paired targets

Both arms are the same 299 targets scored through PoseX's own chain. 300 poses were
produced; 7HG0_UWS drops out of alignment in both arms for the reason documented in
`patches/posex_alignment_resilience.patch` (its pocket selection is empty).

| metric | raw | repaired | delta | gained | lost | p |
|---|---|---|---|---|---|---|
| tetrahedral chirality pass | 74.92% | **99.00%** | +24.08 | 72 | 0 | 4.2e-22 |
| double-bond stereo pass | 98.33% | 99.67% | +1.34 | 4 | 0 | 0.125 |
| PB valid | 11.71% | **23.75%** | +12.04 | 37 | 1 | 2.8e-10 |
| PoseX success | 4.68% | **8.70%** | +4.01 | 13 | 1 | 0.0018 |
| RMSD <= 2 A | 19.73% | 20.07% | +0.33 | 1 | 0 | 1 |

Chirality failure 25.08% -> 1.00%. Of 75 raw failures, 3 survive repair.
Exact McNemar throughout.

RMSD is essentially unmoved, as it should be: the operator repairs stereochemistry, it
does not improve placement. The PoseX success gain is bought entirely through the
PoseBusters gate, which is the claim being made.

Under PoseX's own cross-dock estimator (group-averaged, restricted to the 71 groups in
this subset) success goes 2.82% -> 8.45% with RMSD <= 2 A unchanged at 12.68%. Both
estimators are reported because PoseX's printed figure uses the full 1312-set group count
as denominator and is therefore diluted on a subset; the per-target table above is the
paired comparison and is the primary reading.

## Against the pre-registered criteria

* **Primary — PASS.** Chirality failure <= 5% after repair: 1.00%.
* **Harm — FAIL.** Criterion was "<= 2% of previously-passing targets broken". One of 14
  previously-passing targets broke = 7.14%.
* **Fidelity — FAIL, as pre-registered.** Median heavy-atom shift 0.646 A against a
  0.5 A criterion (p25 0.394, p75 1.241, max 3.752). The pre-registration recorded this
  as expected to fail for TankBind, driven by the receptor clash term.
* **Secondary — reported above.** +4.01 pp PoseX success, p = 0.0018.
* **Kill criterion — not triggered.** Would have required chirality failure above 20%.

### On the harm failure

It is one target, 7ZWG_QY2, and it is diagnosable. The repair inverted one E/Z bond; the
subtree rotation that achieved it bent an aromatic ring out of plane (max atom
displacement 2.53 A), so `aromatic_ring_flatness` flipped True -> False and RMSD went
1.400 -> 1.679 A. The v2 planarity term constrains double-bond flatness, not aromatic
ring flatness. That is a real gap in the operator, not a scoring artefact.

Two things must be said about the 7.14% and not conflated. First, the criterion is failed
as written, and it is recorded as failed. Second, the criterion has no resolution at this
n: with 14 previously-passing targets the smallest non-zero harm expressible is 7.14%, so
only zero losses could have passed it. That is a defect in how the criterion was written
for a low-baseline method, discovered after the fact, and it does not convert a fail into
a pass. On the two denominators that do have resolution the harm is small: 1 of 35
previously PB-valid (2.86%), 0 of 59 previously RMSD <= 2 A.

The honest statement is: the mechanism transfers to cross-docking, and the operator has a
known aromatic-ring-flatness gap that cost one target here.

## Specificity controls

* 172 targets with zero stereocentres and zero E/Z bonds: **0 modified**, byte-identical.
* 47 targets with stereocentres already correct: **0 modified**, byte-identical.

The operator is inert where there is nothing to repair. This is by construction, and the
check confirms the construction holds rather than discovering anything.

## Against the recorded prediction

The pre-registration predicted smaller headroom on cross-docking than self-docking,
because published chirality failure is lower there (28.51% vs 37.05% for TankBind).

Observed on this subset: raw chirality failure 25.08% cross-dock vs 70.97% self-dock on
our own runs. Headroom was indeed smaller. PoseX success gain was +4.01 pp cross-dock
against +3.76 pp self-dock — comparable, not smaller, because cross-docking's raw PB
validity is lower, so each repaired target is more likely to be the marginal one that
crosses the gate. The direction of the prediction held; the success-gain magnitude did
not shrink with it, for a reason that is visible in the PB-valid column (+12.04 pp).
