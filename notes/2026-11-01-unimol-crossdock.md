# Uni-Mol cross-docking: gate 0.49 pp, success 54.50% -> 64.50%. The 2x2 is complete.

Date: 2026-11-01.

## The Kaggle run was truncated and its printed gate was invalid

Inference succeeded: 1312/1312 poses on a Tesla T4. Alignment did not. PoseX's alignment
stage threw a pymol.CmdException and aborted at **256 of 1312**, and the notebook then
scored those 256 and printed a gate that looked fine (RMSD 69.92% vs 66.84% published).

It was not fine. Those 256 are the first targets processed in order, not a sample. Scored
properly on 1310 the RMSD is 66.87%, so the truncated subset was off by 3.08 pp, in the
flattering direction.

This is the **second independent time** this PoseX defect has silently truncated a
cross-docking run in this project -- first TankBind, now Uni-Mol, different methods and
different machines. The Kaggle notebook clones PoseX from GitHub and so does not carry
our alignment patch. Fix: the poses were already zipped by the notebook, so only the CPU
stages were redone locally with the patch, and 1310/1312 aligned.

Nothing about the inference was repeated. The two dropped targets are the known
empty-pocket-selection cases.

## Reproduction gate -- the tightest of the five

| metric | published | ours (n=1310) | delta |
|---|---|---|---|
| RMSD <= 2 A | 66.84% | 66.87% | +0.03 |
| PB valid | 73.93% | 73.44% | -0.49 |
| chirality failure | 18.37% | 18.55% | +0.18 |
| PoseX success | 54.65% | 54.50% | -0.15 |

Largest deviation 0.49 pp.

## Repair, frozen v2.1, no retuning

| metric | raw | repaired | gained | lost | p |
|---|---|---|---|---|---|
| chirality failure | 18.55% | **0.99%** | 230 | 0 | 1.2e-69 |
| PB valid | 73.44% | **91.07%** | 231 | 0 | 5.8e-70 |
| PoseX success | 54.50% | **64.50%** | 131 | 0 | 7.4e-40 |
| RMSD <= 2 A | 66.87% | 66.64% | 3 | 6 | 0.51 |
| double-bond stereo | 98.85% | 100.00% | 15 | 0 | 6.1e-05 |

248 of 1312 targets touched, median heavy-atom shift 0.304 A (the smallest of any set).
Achiral control: 691 targets with no stereocentres and no E/Z bonds, **0 modified**,
byte-identical.

Harm: 0 of 714 previously-passing successes, 0 of 962 previously PB-valid, 6 of 876
previously within 2 A (0.68%, or 0.46% of all targets). Passes the revised three-part
harm criterion on every denominator.

## Prediction check

The cross-docking pre-registration predicted smaller headroom on cross-docking than
self-docking because published chirality failure is lower there. For Uni-Mol: 20.89%
self-dock vs 18.55% cross-dock raw, and the success gain was +10.86 pp self-dock vs
+10.00 pp cross-dock. Direction and magnitude both correct.

## Two things to report honestly

1. **v2.1 broke aromatic ring flatness on 3 targets here.** It broke 0 on both TankBind
   sets and 1 on Uni-Mol self-docking. The paper's wording must become "breaks 0-3
   depending on set", not "breaks zero". The aromatic term reduces the regression by
   roughly an order of magnitude; it does not eliminate it.
2. **RMSD lost 6 targets and gained 3** (net -3, p = 0.51). Not significant, but this is
   the first set with a non-trivial RMSD loss column and it is stated rather than folded
   into a net figure.

## Status

The 2x2 is complete: both methods x both docking regimes, plus the held-out Astex set.
Five reproduction gates, all passed. No compute items remain.
