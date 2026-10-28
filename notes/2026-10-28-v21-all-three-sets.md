# v2.1 across all three sets: v2's ring damage scaled with how far it moved atoms

Date: 2026-10-28. Pre-registration: `notes/2026-10-28-prereg-v21-aromatic.md`.
`w_arom = 80.0` throughout, the value declared before implementation and never changed.

## The three sets

### Uni-Mol self-docking, n = 718

| metric | raw | v2 | v2.1 | v2 -> v2.1 |
|---|---|---|---|---|
| PoseX success | 60.31% | 71.17% | 71.17% | +0 / -0 |
| tetrahedral chirality | 79.11% | 99.30% | 99.30% | +0 / -0 |
| PB valid | 73.26% | 92.20% | 92.20% | +0 / -0 |
| aromatic ring flatness | 100.00% | 99.30% | 99.86% | +4 / -0, p = 0.125 |

A clean null on every headline metric. **The committed Uni-Mol result is unchanged by
v2.1** and stands exactly as reported.

### TankBind self-docking, n = 718

| metric | raw | v2 | v2.1 | v2 -> v2.1 |
|---|---|---|---|---|
| aromatic ring flatness | 84.82% | **76.88%** | **89.42%** | +90 / -0, p = 1.6e-27 |
| PB valid | 5.99% | 18.66% | 23.26% | +34 / -1, p = 2.1e-09 |
| PoseX success | 3.76% | 7.52% | 8.77% | +9 / -0, p = 0.0039 |
| tetrahedral chirality | 62.95% | 99.72% | 99.72% | +0 / -0 |
| RMSD <= 2 A | 16.85% | 17.27% | 17.83% | +4 / -0 |

### TankBind cross-docking, n = 299

Reported in full in `notes/2026-10-28-v21-crossdock-result.md`. Ring flatness
87.29% -> 81.94% (v2) -> 89.97% (v2.1); PoseX success 4.68% -> 8.70% -> 9.36%.

## The finding

v2 was damaging aromatic ring flatness on every set, and the amount scaled with how far
it had to move atoms:

| set | median heavy-atom shift | targets v2 broke | rate |
|---|---|---|---|
| Uni-Mol self-dock | 0.399 A | 5 | 0.7% |
| TankBind cross-dock | 0.646 A | 17 | 5.7% |
| TankBind self-dock | 1.352 A | 58 | 8.1% |

v2.1 breaks 0 on both TankBind sets and 1 on Uni-Mol, and additionally repairs rings that
the predictors themselves got wrong (33 on TankBind self-dock, 8 on cross-dock).

On TankBind self-docking v2's ring-flatness rate (76.88%) sat **8 points below the raw
input it was repairing** (84.82%). The operator was making that property substantially
worse while making stereochemistry better. The headline success rate hid it completely,
because a target already failing several other PoseBusters checks does not change
category when one more check flips.

Three points do not establish the mechanism, but the ordering is monotonic and is what
the mechanism predicts: the gradient stage buys stereochemistry by paying in ring
geometry, and it pays more when it has further to move.

## Why this was invisible until now

The defect was found only because one cross-docking target crossed from pass to fail on
it. Everywhere else it was absorbed by targets that were failing anyway. This is the
argument for reporting the PoseBusters gate per check rather than as a single number, and
it is now the project's clearest worked example of it.

## Scorecard against the pre-registration

* **Primary mechanism (stereochemistry) unaffected:** confirmed on all three sets.
  Chirality +0/-0 and E/Z +0/-0 everywhere. v2.1 does not touch the stereochemistry.
* **Kill criterion:** not triggered on any set. v2.1 never corrects fewer stereocentres
  and never loses net targets.
* **Prediction 1 (7ZWG_QY2 recovers):** half wrong -- rings recovered, target still fails
  on RMSD. Recorded in the cross-dock note.
* **Prediction 4 (median shift unchanged or lower):** wrong in direction, trivially.
* **Prediction 5 (gain about one target per set):** underestimated. The defect was far
  more widespread than the single observed failure implied.

## Status of v2 vs v2.1

v2.1 **strictly dominates** v2: on all three sets it is never worse on any reported
metric, and the kill criterion is clear everywhere.

v2 nonetheless remains the headline **pre-registered** operator for every result already
committed, and those tables are not rewritten. v2.1 is post-hoc, labelled as such, and
reported alongside. Which one a write-up leads with is a decision to make deliberately
and to state plainly either way -- not something to settle by picking the better number.

## Still outstanding

The Astex Diverse set (85 targets) remains untouched and is the one genuinely held-out
test available. Running the final operator there, once chosen, would be the only
out-of-sample evidence in the project.
