# Relaxation does not fix chirality, and causes it. Two more DeepDock hypotheses dead.

Date: 2026-10-31.

## 1. Force-field relaxation, all 24 released result sets

Recomputed chirality failure from PoseX's `with_relaxation` result files and compared
against the unrelaxed ones. Data: `data/posex_relaxation_chirality.csv`.

**It does not repair the defect.** Across the 10 Cartesian methods the mean change is
+0.11 pp. Zero of 10 improve by more than 1 pp; 3 get worse. Wilcoxon signed-rank finds no
reduction (p = 0.87). PoseMend on the same two methods we run it on: 20.89% -> 0.70% and
37.05% -> 0.28%.

Why: a local minimiser starting from an inverted centre must pass through a planar,
high-energy configuration to reach the correct one, and nothing rewards it for doing so.
The error is topological; gradient descent does not cross topological barriers.

**It CREATES the defect where it did not exist.** 7 of 14 torsion/rigid methods come back
with a HIGHER chirality failure rate after relaxation, and none comes back lower
(one-sided Wilcoxon, p = 0.0088):

| method | unrelaxed | relaxed |
|---|---|---|
| EquiBind | 0.00% | 2.51% |
| DynamicBind | 0.00% | 0.84% |
| AutoDock Vina | 0.00% | 0.28% |
| DiffDock | 0.00% | 0.28% |
| DiffDock-L | 0.00% | 0.14% |
| DiffDock-Pocket | 0.00% | 0.14% |
| DeepDock | 22.98% | 24.79% |

This follows from the invariance proposition and we should have predicted it in advance.
The guarantee holds over a method's OUTPUT PARAMETERISATION. Relaxation is a Cartesian
operation: it moves every atom independently and is not constrained to determinant +1.
Bolting it onto a torsional method destroys exactly the invariance that made that method
safe. A pipeline that docks torsionally and then relaxes has silently converted a method
that could not produce the wrong enantiomer into one that can.

Recorded as a prediction made after the fact, not before. It is reported as confirmation
of the mechanism, not as a pre-registered result.

## 2. DeepDock: two more hypotheses tested and rejected

**Improper canonicalising transform.** `get_random_conformation` ends with RDKit's
`CanonicalizeConformer`, which aligns to principal axes of inertia. Built from raw
eigenvectors it could be a reflection. Tested on 199 chiral benchmark ligands: recovered
transform determinant +1.000000 in every case, 0 chirality changes. REJECTED.

**The conformer pipeline itself.** Reimplemented DeepDock's geometric path verbatim
(`get_torsions`, `SetDihedral`, `GetTransformationMatrix`, `apply_changes`,
`get_random_conformation`) and ran it on 252 chiral ligands with the authors' seed.
Chirality inverted in 0 cases. Also verified `copy.copy` on an RDKit Mol is a DEEP copy,
killing a suspected shared-conformer aliasing bug. REJECTED.

Five hypotheses now tested and rejected: distortion, input conformer, extractor,
canonicalisation, conformer pipeline. The fault is not in the search, not in the input and
not in the geometry. Remaining surface: the boundary between DeepDock's output and the
scoring pipeline. Closing it needs DeepDock's output poses, which the public release does
not contain (verified: both released folders hold scored CSVs only, no poses).

## 3. Harm criterion, redesigned prospectively

The cross-docking harm criterion failed AND was unsatisfiable: with 14 previously-passing
targets the smallest expressible non-zero harm is 7.14%, against a 2% threshold.

Superseding criterion for all subsequent work:

1. **Absolute harm.** Broken targets <= 2% of ALL evaluated targets (resolution 1/n).
2. **Conditional harm.** Among previously-passing targets, the one-sided 95%
   Clopper-Pearson UPPER BOUND on breakage <= 10%.
3. **Evaluability, checked before the run.** The minimum detectable non-zero harm,
   1/n_pass, is computed and recorded IN the pre-registration. Where it exceeds the
   threshold, the criterion is declared not evaluable at that baseline in advance, rather
   than failed after the fact.

Clause 3 is the actual fix: it turns an error discoverable only after the data exist into
one caught while the pre-registration is being drafted.

NOT reapplied to the cross-docking result. Re-scoring a finished experiment against a
criterion written after seeing it is the practice this protocol exists to prevent.
