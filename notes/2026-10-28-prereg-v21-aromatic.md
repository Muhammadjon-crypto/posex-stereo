# Pre-registration: v2.1, an aromatic-ring planarity term

Date: 2026-10-28. **Written and committed before the term is implemented or any v2.1
pose exists.**

## Why this is a pre-registration and not just a bug fix

The gap was found by inspecting cross-docking results, which are test data. Fixing an
operator against observations from the test set and then reporting the improved number is
tuning on the test set. The protocol that keeps the result honest:

1. The change, its weight, and its predicted effects are written down first (this file).
2. v2 remains the headline, pre-registered result everywhere it is already reported.
   v2.1 is reported as a post-hoc improvement, labelled as such, never substituted for v2
   in the self-docking or cross-docking tables already committed.
3. Both are reported side by side even if v2.1 is worse.

## The defect

Target 7ZWG_QY2, TankBind cross-docking. One E/Z bond was repaired. The repair bent two
fused aromatic rings:

| ring | aromatic | out-of-plane extent, raw | after v2 repair |
|---|---|---|---|
| (9,10,11,12,17,18) | yes | 0.170 | 0.645 |
| (12,13,14,15,16,17) | yes | 0.031 | 0.586 |

PoseBusters `aromatic_ring_flatness` flipped True -> False, and the target was lost from
PoseX success. Max atom displacement 2.53 A.

The cause is not the subtree rotation, which is rigid and preserves internal geometry
exactly. It is the gradient stage. v2's `w_plan` term constrains only the four atoms
around the E/Z bond. Nothing in the objective penalises buckling an aromatic ring, so the
E/Z and clash terms can buy a lower objective by paying in ring planarity.

## The change

For every aromatic ring in the ligand, each consecutive atom quadruple (i, i+1, i+2, i+3)
around the ring contributes `w_arom * V^2`, where V is the same signed volume determinant
already used for stereocentres and for `w_plan`. V = 0 exactly when the four atoms are
coplanar. The analytic gradient is the one already implemented and gradient-checked for
the existing planarity term; no new math is introduced.

**Weight: `w_arom = 80.0`**, set equal to `w_plan` by analogy -- same functional form,
same units, same role. It is NOT tuned, and will not be tuned after seeing results. If 80
turns out to be wrong, that is reported, not corrected into a better number.

Every other weight, margin and cutoff is unchanged from v2.

## Predictions, recorded in advance

1. **7ZWG_QY2 recovers.** `aromatic_ring_flatness` returns True and the target returns to
   PoseX success.
2. **Stereochemistry performance is unchanged within noise** on all three result sets.
   The new term acts on rings, not on stereocentres; chirality correction counts should
   move by at most one or two targets in either direction.
3. **No effect where no aromatic ring is near the repair.** Targets whose repaired
   subtree contains no aromatic ring should be bit-identical to v2.
4. **Median heavy-atom shift unchanged or slightly lower.** A ring held flat has fewer
   ways to move.
5. **Overall PoseX success: unchanged, or up by about one target per set.** This is a
   narrow fix for a narrow defect. A large gain would mean the term is doing something
   other than what is claimed and would need explaining before being reported as success.

## Kill criterion

If v2.1 corrects fewer stereocentres than v2, or loses more targets than it gains, on any
of the three sets, v2.1 is abandoned and v2 stands. Recorded as a failed improvement, not
quietly dropped.

## Scope of re-running

All three existing sets: Uni-Mol self-dock (718), TankBind self-dock (718), TankBind
cross-dock (299). Same frozen protocol, same scoring chain, same paired tests.

## A genuinely held-out set still exists

The Astex Diverse set (85 targets) has not been touched by this project in any form. It
remains available as a clean out-of-sample test for whichever operator version is final.
Noting it here so that it is on record as untouched as of this date.
