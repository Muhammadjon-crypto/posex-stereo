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

---

## Amendment, same day: DeepDock resolved. It is a counterexample. "Complete separation" is retracted.

DeepDock's parameterisation was determined from its source (`deepdock/DockingFunction.py`,
cloned from the authors' repository), not inferred:

* `dock_compound` optimises a vector of **3 rotation angles + 3 translations + one angle
  per rotatable bond**. Bounds are built as
  `[pi]*3 + target.pos.max(0) + [pi]*len(rotable_bonds)`.
* Torsions are applied with `rdMolTransforms.SetDihedralRad`; placement with
  `TransformConformer(GetTransformationMatrix(values[:6]))`.
* `GetTransformationMatrix` is a standard ZYX Euler matrix. Checked numerically over 2000
  random inputs: **determinant = +1.000000 in every case**. No reflection is reachable.
* Rotatable bonds come from SMARTS `[!$(*#*)&!D1]-&!@[!$(*#*)&!D1]`, which excludes ring
  bonds.

**DeepDock is therefore torsion/rigid-body, and it reports 22.98% chirality failure.**
That is a direct counterexample to the claim as written, and the complete separation
reported above does not hold. Classified correctly, the groups overlap by 21.30 pp and
the Mann-Whitney p weakens to 9.3e-05.

### What was ruled out

* **Geometric distortion.** Recomputed from DeepDock's CSV: bond lengths pass 99.72%,
  bond angles 100% -- exactly what a rigid+torsion method should give. Poses are badly
  placed (16.16% RMSD <= 2 A, 59.33% clash-free) but not distorted, so these are not
  perception failures on mangled geometry. The hypothesis was wrong.
* **A bad input conformer.** DeepDock places `<ID>_ligand_start_conf.sdf`. So do GNINA and
  Interformer, both at **0.00%**. The shared input is therefore not the source.
* **A rebuilding extractor.** PoseX's `extract_deepfold_output` is a plain `shutil.copy`
  of the SDF. No atom reordering, no template transplant.

### Where that leaves it

DeepDock's optimisation is mathematically incapable of inverting a stereocentre, its
geometry is intact, its input is the same file two 0.00% methods consume, and its
extraction copies bytes. Yet 23% of its poses fail the chirality check. **The mechanism is
unexplained**, and until it is explained the claim must be stated in its weaker form:

> Output parameterisation is **strongly associated** with chirality failure
> (p = 9.3e-05, all 23 methods). Every Cartesian method fails on 1.68-37.60% of poses.
> Twelve of thirteen torsion/rigid methods fail on 0.00-0.29%. **DeepDock is a single
> unexplained exception** at 22.98%.

That is still a real and publishable finding, and the honest version of it. The mechanism
argument -- rotations and torsions cannot change the sign of a chiral volume -- remains
mathematically valid; what is now open is why one implementation that obeys it
nonetheless produces the failures.

### The useful next step

Resolving DeepDock requires its actual output poses, which the released archive does not
include (only scored CSVs). Either run DeepDock on a handful of targets, or inspect the
per-target rows of its CSV against its inputs. Until then the exception stands on the
record, stated, not smoothed over.

### A note on how this came out

The complete-separation version of this result was written up earlier today with DeepDock
flagged as the single highest-value check, and the check falsified it within the hour.
That is the pre-registration discipline working on an analysis rather than an experiment:
the weak point was named in advance, so the refutation was cheap and unambiguous instead
of being something a reviewer found later.

---

## Replication on cross-docking (n = 1310-1312 per method)

Recomputed the same way from PoseX's released cross-docking CSVs. Four times the
self-docking sample, on the harder task.

| | self-dock | cross-dock |
|---|---|---|
| torsion/rigid excl. DeepDock, max | 0.29% | 0.86% |
| of which at exactly 0.00% | 10 of 13 | 11 of 13 |
| Cartesian range | 1.68 - 37.60% | 2.29 - 28.51% |
| gap excl. DeepDock | +1.39 pp | +1.43 pp |
| Mann-Whitney, **DeepDock counted as torsion/rigid** | p = 9.3e-05 | **p = 7.6e-05** |
| Mann-Whitney excluding DeepDock | p = 1.5e-05 | p = 1.1e-05 |

The headline p-values above count DeepDock in the torsion/rigid group, which is where the
source says it belongs and which works against the claim. The association replicates at
that standard.

Per-method rates agree closely across the two benchmarks: **Spearman rho = 0.941,
p = 7.6e-12 over 24 methods**. Chirality failure is a property of the method, not of the
docking task.

### The exception is extraordinarily stable

| | self-dock | cross-dock |
|---|---|---|
| DeepDock | 22.98% | 23.02% |

Different benchmarks, different receptors, 718 vs 1312 targets, and the rate differs by
0.04 pp. Whatever produces DeepDock's failures is a precise systematic property of the
method, not noise or a handful of pathological targets. That makes it a tractable open
question rather than a loose end, and it is the obvious next thing to chase.

### Status of the claim after replication

> Output parameterisation is strongly associated with chirality failure, replicated on
> two independent benchmarks (p = 9.3e-05 and 7.6e-05, all 23 methods, DeepDock counted
> against the claim). Every Cartesian-output method fails on 1.68-37.60% of poses.
> Twelve of thirteen torsion/rigid methods fail on 0.00-0.86%. DeepDock is a single
> exception whose mechanism is unexplained and whose rate is identical across both
> benchmarks to within 0.04 pp.

Astex has only two methods released (TankBind, Uni-Mol), too few to test the grouping, so
it is not used here.
