# v2.1 on cross-docking: v2's ring defect was systematic, not one target

Date: 2026-10-28. Pre-registration: `notes/2026-10-28-prereg-v21-aromatic.md`, committed
before the term was implemented. `w_arom = 80.0`, not tuned, unchanged from the value
declared there. Every other weight identical to v2.

## Correctness of the implementation, checked before use

* Analytic gradient vs finite differences: worst relative error **2.0e-08**.
* Energy exactly 0.0 on a perfectly flat ring; 150.0 with one atom 0.5 A out of plane.
* `w_arom = 0.0` default reproduces v2 **byte-identically** on all 300 cross-dock poses,
  so every previously committed v2 result remains regenerable from the edited file.

## Result, TankBind cross-docking, n = 299 paired

| metric | raw | v2 | v2.1 | v2 -> v2.1 |
|---|---|---|---|---|
| tetrahedral chirality | 74.92% | 99.00% | 99.00% | +0 / -0 |
| double-bond stereo | 98.33% | 99.67% | 99.67% | +0 / -0 |
| **aromatic ring flatness** | 87.29% | **81.94%** | **89.97%** | +24 / -0, p = 1.2e-07 |
| PB valid | 11.71% | 23.75% | 27.42% | +11 / -0, p = 0.00098 |
| PoseX success | 4.68% | 8.70% | 9.36% | +2 / -0 |
| RMSD <= 2 A | 19.73% | 20.07% | 20.07% | +1 / -1 |

## The finding that matters

**v2 broke aromatic ring flatness on 17 targets that TankBind had got right.** That is a
systematic defect, not the single lost target that exposed it. v2's ring-flatness rate
(81.94%) is *below* the raw input it was repairing (87.29%) -- the operator was making
that property worse while making stereochemistry better, and the only reason it was
visible at all is that on one target it happened to cost a PoseX success.

v2.1 breaks **0** targets, repairs all **17** of v2's, and fixes **8** more that were bad
in TankBind's raw output. It ends above raw rather than below it.

This is now a worked example of why the PoseBusters gate is reported in full rather than
summarised: a per-check column caught a regression that the headline success rate hid.

## Predictions, scored honestly

1. **7ZWG_QY2 recovers -- HALF WRONG.** Ring flatness recovered (False -> True) and the
   two fused rings went from 0.645 / 0.586 out-of-plane extent to 0.000 / 0.001, flatter
   than TankBind's raw output. But the target did **not** return to PoseX success: its
   RMSD went 1.679 -> 2.144 A and crossed the 2 A threshold. Holding the rings flat moved
   the strain into placement. The prediction named the mechanism correctly and the outcome
   wrongly.
2. **Stereochemistry unchanged -- CORRECT, exactly.** Chirality +0/-0, E/Z +0/-0. The term
   acts on rings and leaves the stereochemistry machinery untouched.
3. **No effect without aromatic rings -- CORRECT.** 64 of 300 poses changed; all 64 have
   aromatic rings, 0 without.
4. **Median shift unchanged or slightly lower -- WRONG, slightly.** 0.646 -> 0.666 A. The
   direction was wrong, the magnitude trivial. A flat-held ring does not have fewer ways
   to move; it displaces neighbouring atoms instead.
5. **Gain about one target per set -- UNDERESTIMATED.** PoseX success +2, within range,
   but PB valid +11 and ring flatness +24 are well above what "a narrow fix for a narrow
   defect" implied. The pre-registration required a large gain to be explained before
   being reported as success. The explanation is established above and is the claimed
   mechanism, not a different one: v2 was damaging 17 targets, so removing the damage
   recovers more than the single observed failure suggested. The error was in my estimate
   of how widespread the defect was, not in the mechanism.

## Kill criterion

Not triggered. Chirality +0/-0, E/Z +0/-0, PoseX success +2/-0. v2.1 corrects no fewer
stereocentres than v2 and loses no targets.

## Status

v2 remains the headline pre-registered operator for the self-docking and cross-docking
results already committed. v2.1 is a post-hoc improvement and is labelled as such. It is
not substituted into any existing table. Re-running the two self-docking sets under v2.1
is next, as the pre-registration requires.
