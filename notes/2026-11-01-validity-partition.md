# The invariance argument generalises: it partitions the whole validity battery

Date: 2026-11-01. Data: `data/posex_allchecks_selfdock.json` (nine checks x 24 methods,
recomputed from PoseX's released result files).

## The derivation, fixed before the rates were examined

Proposition 1 is not specific to chirality. Every operation in a torsional
parameterisation -- translation, rigid rotation, torsion about a non-ring single bond --
is a rigid motion of the subtrees it acts on. So such a method cannot alter ANY quantity
fixed by the conformer's bonded geometry:

**Protected** (cannot fail, by construction): tetrahedral chirality, bond lengths, bond
angles, aromatic ring flatness, double-bond flatness, double-bond stereochemistry.

**Free** (depends on the DOF the method actually varies): intramolecular steric clash,
internal energy, minimum distance to protein.

Six and three, assigned from the corollary before looking.

## Result

Ranked by p-value (Cartesian vs torsional, DeepDock counted torsional against us):

| rank | check | p | predicted |
|---|---|---|---|
| 1 | tetrahedral chirality | 9.3e-05 | protected |
| 2 | aromatic ring flatness | 0.0022 | protected |
| 3 | double-bond flatness | 0.0073 | protected |
| 4 | bond lengths | 0.0099 | protected |
| 5 | double-bond stereochemistry | 0.015 | protected |
| 6 | bond angles | 0.020 | protected |
| 7 | min distance to protein | 0.139 | free |
| 8 | intramolecular clash | 0.465 | free |
| 9 | internal energy | 0.581 | free |

**All six protected checks rank above all three free checks.** Probability of that
ordering by chance 1/C(9,3) = 0.012. Mann-Whitney on the p-values themselves: 0.012.
Fisher over the protected set: p = 1.7e-09. Fisher over the free set: p = 0.36. Cartesian
is worse on every protected check and on none of the free ones.

## The honest limit

Underpowered per check at 24 methods. Holm across all nine leaves only chirality (0.001)
and aromatic ring flatness (0.018) individually significant; the other four protected
checks sit at 0.051-0.079 -- consistent, inconclusive. The claim is made at the level of
the PARTITION (p = 0.012), not per check, and the paper says so.

## Two anomalies, reported not excluded

- **Interformer fails bond angles on 13.80%** of poses despite being torsional. Suggests a
  Cartesian refinement stage its description does not emphasise.
- **Several torsional methods fail E/Z at 1-4%** (AutoDock 3.82%, SurfDock 2.79%, DiffDock
  variants ~2%). Cannot come from rotating single bonds; most likely their own
  ligand-preparation step rebuilds a conformer.

Same class as DeepDock: the parameterisation bounds what the SEARCH can do, and a pipeline
is more than its search. That framing is now in the paper.

## Why this matters for the project

It upgrades the contribution from "a rule about chirality" to "output parameterisation
determines which physical-validity properties a method can violate at all", with chirality
as the worked instance and PoseMend as the tool for the protected property that matters
most. It also yields a prediction usable without running anything: a torsional method gets
six of nine checks by construction and must earn three; a Cartesian method must earn all
nine.
