# Output parameterisation predicts chirality failure across all 23 PoseX methods

Date: 2026-10-28.

## The claim

A docking method's **output parameterisation** determines whether it can break ligand
chirality at all:

* A method that emits **per-atom Cartesian coordinates** can place atoms in any
  arrangement, including the mirror image of the correct one. Nothing in the
  parameterisation forbids it.
* A method that emits a **rigid-body transform and/or torsion angles** applied to a
  conformer built from the molecular graph **cannot** invert a stereocentre. Rotations
  and translations preserve chirality, and rotating about a single bond does not change
  the sign of any chiral volume.

This was the explanation the project already used for why repair is possible. Stated this
way it is also a **falsifiable prediction about every method in PoseX**, testable without
running anything.

## Data and method

PoseX publishes the full scored result CSV for every method
(`posex_results/no_post_processing`, linked from its README). These are the same files
this project produces, with the per-check PoseBusters columns.

Chirality failure was **recomputed from those CSVs** for all 23 methods on the
self-docking set (n = 678-718 per method), not taken from any table. Computed figures are
in `data/posex_published_selfdock_all24.csv`.

Each method was then classified by its output parameterisation from its published
architecture.

## Result

| torsion / rigid-body | % | | Cartesian | % |
|---|---|---|---|---|
| AutoDock Vina | 0.00 | | Boltz-1x* | 1.68 |
| DiffDock | 0.00 | | NeuralPLexer | 7.31 |
| DiffDock-L | 0.00 | | RoseTTAFold-AA | 9.13 |
| DiffDock-Pocket | 0.00 | | Chai-1 | 14.21 |
| DynamicBind | 0.00 | | AlphaFold3 | 15.62 |
| EquiBind | 0.00 | | Protenix | 17.40 |
| Interformer | 0.00 | | Uni-Mol | 18.52 |
| GNINA | 0.00 | | Boltz-1 | 22.21 |
| MOE | 0.00 | | FABind | 34.68 |
| SurfDock | 0.00 | | TankBind | 37.60 |
| Glide IFD | 0.14 | | | |
| Discovery Studio | 0.29 | | | |
| Glide | 0.29 | | | |

**Complete separation.** Highest torsion/rigid method: 0.29%. Lowest Cartesian method:
1.68%. No overlap. Ten of thirteen torsion/rigid methods are at **exactly 0.00%**.

Mann-Whitney U, Cartesian > torsion/rigid: **p = 1.5e-05**, against a floor of 8.7e-07 at
these group sizes -- the test is near its maximum attainable significance.

## The within-group exception the claim predicts

*Boltz-1x is the lowest Cartesian method at 1.68%, and it is the one method documented to
add an **explicit chirality correction** on top of a Cartesian output. Every other
Cartesian method sits between 7.31% and 37.60%.

So the exception is not a problem for the claim; it is the claim's own prediction. It is
also, in effect, an existence proof for PoseMend's premise: bolting a stereochemistry
correction onto a Cartesian-output method moves it from the Cartesian range to near the
torsion/rigid range. Boltz-1x does it inside the model. PoseMend does it post-hoc, to any
method, without retraining.

## The unresolved case, stated rather than buried

**DeepDock (22.98%) is not classified.** Its PoseX runner calls `dock_compound` with a
differential-evolution search (popsize = 150), but the optimisation variables could not
be confirmed from sources reachable here. If DeepDock optimises torsions and rigid-body
placement, it is a **counterexample** and the claim needs amending.

Sensitivity:

| DeepDock treated as | p | separation |
|---|---|---|
| excluded (as above) | 1.5e-05 | complete, 1.39 pp gap |
| Cartesian | 9.8e-06 | complete, 1.39 pp gap |
| torsion/rigid | 9.3e-05 | **overlap, -21.30 pp** |

The result survives in significance either way, but the *complete separation* -- the
interesting part -- does not survive DeepDock being torsion-based. Resolving DeepDock's
parameterisation from its source is the single highest-value check on this analysis.

## Limitations, plainly

1. **The classification was made after seeing the numbers.** The architectures are public
   and the criterion is mechanical, but this is a post-hoc test, not a pre-registered
   one. The honest fix is an independent blind classification: give someone the method
   list and the criterion, without the failure rates, and compare.
2. Classifications for Interformer, DynamicBind and SurfDock rest on reading their
   published architectures, not on their source code.
3. Self-docking only so far. Cross-docking and Astex CSVs are available in the same
   release and should be checked for the same pattern.
4. Correlation across methods is not a controlled experiment. The mechanism is
   mathematically forced, but methods differ in many ways besides parameterisation.

## Why this changes what the project is

PoseMend on its own is a tool that improves a number. With this, it is a tool that
demonstrates a **structural property of docking methods**, and the property predicts
where the tool can help:

* Methods at 0.00% have nothing to repair. PoseMend is inert on them -- which its achiral
  controls already demonstrate.
* Methods in the Cartesian group have 7-38% of poses with broken stereochemistry, and
  that group includes the strongest AI methods by success rate (Uni-Mol at 60.58%,
  AlphaFold3 at 45.47%).

That turns "we improved two methods" into "here is which methods have this defect, why
they have it, and a method-agnostic way to remove it."
