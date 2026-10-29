# Astex held-out result: chirality failure to zero, success nearly tripled, no harm

Date: 2026-10-28. Pre-registration: `notes/2026-10-28-prereg-astex.md`, committed before
any Astex pose existed. Operators frozen; nothing retuned for this set.

## Result, TankBind, n = 85 paired

| metric | raw | v2 | v2.1 | raw -> v2.1 |
|---|---|---|---|---|
| tetrahedral chirality | 68.24% | **100.00%** | **100.00%** | +27 / -0, p = 1.5e-08 |
| double-bond stereo | 94.12% | 96.47% | 97.65% | +3 / -0 |
| PB valid | 8.24% | 29.41% | 30.59% | +19 / -0, p = 3.8e-06 |
| **PoseX success** | **8.24%** | 23.53% | **23.53%** | +13 / -0, p = 0.00024 |
| RMSD <= 2 A | 54.12% | 52.94% | 54.12% | +0 / -0 |
| aromatic ring flatness | 85.88% | 81.18% | 88.24% | +2 / -0 |

**Chirality failure 31.76% -> 0.00%.** All 27 failing targets corrected, none broken.

## Criteria

* **Primary -- PASS.** Chirality failure 0.00% against a <= 5% criterion.
* **Harm -- PASS, on all three denominators.** 0 of 7 previously-passing PoseX successes,
  0 of 7 previously PB-valid, 0 of 46 previously RMSD <= 2 A. The denominator problem
  that made the cross-docking harm criterion unmeetable does not arise, because nothing
  was lost at all.
* **Fidelity -- FAIL, as pre-registered.** Median heavy-atom shift 0.717 A against 0.5 A.
  Expected for TankBind and predicted in advance.
* **Kill criterion -- not triggered.** Would have required chirality failure above 20%.

## Specificity controls

* 31 targets with zero stereocentres and zero E/Z bonds: **0 modified**, byte-identical.
* 19 targets with stereocentres already correct: **0 modified**, byte-identical.

## Predictions, scored

1. **Astex behaves like self-docking -- CORRECT.** Raw chirality failure 31.76%, between
   TankBind self-dock (37.05% published) and cross-dock (25.08%), nearer self-dock, as
   predicted from its cognate receptors.
2. **Chirality failure <= 5% -- CORRECT**, and stronger than predicted: 0.00%.
3. **v2 damages rings, v2.1 does not -- CORRECT.** v2 broke 4 (4.7%), v2.1 broke 0 and
   fixed 2. The damage rate sits where the displacement pattern predicted for a 0.648 A
   median shift, between Uni-Mol's 0.7% and cross-dock's 5.7%.
4. **PoseX success rises -- CORRECT**, +15.29 pp, nearly a tripling. Reported with the
   n = 85 caveat the pre-registration required.

Four for four, in contrast to the v2.1 pre-registration where two of five missed.

## Why this result carries more weight than the others

Every earlier result was produced on data that shaped the operator: v2's weights were set
on Uni-Mol self-docking, and v2.1's aromatic term was added because of a failure seen in
cross-docking results. Astex influenced neither. It is the project's only out-of-sample
evidence, it was pre-registered, and it was spent once.

## The limitation, restated

There is still no published-number reproduction gate for Astex, for the reason given in
the pre-registration: the per-method Astex table is not obtainable from this environment.
The pipeline was gated three times elsewhere and is unchanged here, and the claim is a
paired comparison that needs no absolute reference -- but this set has one fewer check
than the others, and that should be stated in any write-up rather than left out.

## v2 vs v2.1 here

Identical on PoseX success (23.53% both) and chirality (100% both). v2.1 is ahead only on
ring flatness (88.24% vs 81.18%) and E/Z (97.65% vs 96.47%). Consistent with every other
set: the aromatic term protects a validity property without touching the stereochemistry
mechanism.
