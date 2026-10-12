# Reproduction gate — result and what follows

## Outcome: FAILED as pre-registered

Uni-Mol Docking V2, PoseX self-docking, 718 targets, no post-processing on either side.

                        ours      published    gate
    RMSD <= 2 A        75.35%      73.68%       -
    PB-valid           60.31%      60.58%       -
    aggregate diff      0.28 pp                 <= 2.0   PASS
    per-target agree   92.20%                   >= 95%   FAIL

The gate fails. Recorded as a failure, not reinterpreted into a pass.

## Why the failure does not look like a pipeline error

- 56 disagreements out of 718, split **27 / 29** by direction. A binomial test on that
  split gives p ~ 0.89 against a fair coin. A systematic error (wrong file mapping,
  misparsed column, bad extraction) produces a skewed split and destroys the aggregate.
  Here the aggregate matches to 0.28 pp.
- **34 of the 56** had an *identical* RMSD outcome and differed only on a validity check.
  The pose was equally good; a threshold-adjacent check tipped.
- Known sources of run-to-run difference: `fp16=True` inference on a different GPU;
  RDKit 2026.x here vs `rdkit=2024.09.1` pinned by PoseX, which changes the conformers
  generated inside `--conf-size 10`; and no fused CUDA kernels, so layernorm and softmax
  are mathematically equivalent but not bitwise identical.

## The threshold may have been the thing that was wrong

95% was chosen before anyone knew Uni-Mol's intrinsic run-to-run variance. If the model
does not reproduce *itself* to 95%, the threshold was unachievable and the reproduction is
as faithful as the model permits.

That is a claim, so it gets measured rather than asserted. Test specified before running:

> Re-run 200 fixed targets with the RDKit/KMeans seed changed from 42 to 43 (hardcoded in
> `predictor/processor.py`, patched to read `UNIMOL_SEED`). Score identically. Compare
> seed-43 against our own seed-42 on those same targets.
>
> - self-agreement <= 95%  -> the threshold was mis-specified; reproduction stands.
> - self-agreement  ~99%   -> sampling noise does NOT explain 92.20%; hunt the bug.

Notebook: `notebooks/unimol_selfconsistency.ipynb`.

## Why this does not by itself endanger the project

The tool evaluation is paired within our own poses: repaired vs baseline, target by target,
same poses on both sides. Variance between our environment and the authors' never enters
that comparison. The gate exists to establish that our pipeline is faithful enough to
interpret, and a 0.28 pp aggregate match with symmetric per-target flips is evidence that
it is. But the gate as written failed, and the project does not proceed to tool claims
until the self-consistency number is in hand.

## Deviation from the pre-registration, recorded

The gate was specified against the relaxed published table. `openff-toolkit` has no PyPI
distribution and PoseX's `openmm_helper.py` imports it, so OpenMM relaxation could not be
run in this environment. The gate was moved to the raw (no post-processing) comparison.
This is arguably the cleaner test of inference reproduction, since it removes OpenMM as a
second source of variance, but it IS a change from what was pre-registered and is logged
as one. Relaxation is deferred, not abandoned; it matters later for the incumbent baseline.
