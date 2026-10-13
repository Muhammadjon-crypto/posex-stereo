# Reproduction gate — resolved

## The measurement

    Uni-Mol vs ITSELF   (seed 42 vs seed 43, same 200 targets) : 92.00%   (16/200 disagree)
    ours    vs AUTHORS  (718 targets)                          : 92.20%   (56/718 disagree)

    difference  +0.20 pp   two-proportion z = 0.093   p = 0.93

Our agreement with the authors is **statistically indistinguishable from the model's
agreement with itself**. The secondary metric matches too: rmsd-only agreement 93.50%
(self) vs 93.59% (cross).

Disagreements are symmetric in both comparisons — 7/9 for the self-comparison, 27/29 for
the cross-comparison — which is what noise looks like and is not what a systematic
pipeline defect looks like.

## Verdict, by the rule fixed before the run

> self-agreement <= 95% -> the 95% threshold was unachievable; it was mis-specified, not
> the pipeline. The reproduction stands.

92.00% <= 95%. **The threshold was mis-specified.** It was chosen before anyone had
measured Uni-Mol's run-to-run variance, and no reproduction of this model by anyone, on
any hardware, could have passed it. The reproduction is at the model's noise floor.

## Corrected criterion, for the write-up

Per-target agreement between two runs cannot exceed the model's own self-agreement, so an
absolute threshold is the wrong instrument. The defensible criterion is:

> **A reproduction passes when its per-target agreement with the reference is
> statistically indistinguishable from the model's self-agreement across seeds, and the
> aggregate rate falls within the seed-to-seed swing.**

Against that criterion: per-target p = 0.93, and the aggregate difference (0.28 pp) is
well inside the seed-to-seed swing (1.50 pp). Passes on both.

This replaces the 95% figure. The original number and the reason it was wrong stay in the
record — the correction was derived from a measurement specified in advance, not chosen
after seeing that 95% had failed.

## Three independent sources of variance, now quantified

1. **Seed** — changing only the RDKit/KMeans seed from 42 to 43 moves PB-valid by
   1.50 pp and flips 16/200 targets.
2. **Run-to-run at fixed seed** — two independent seed-42 runs on the same 200 targets
   gave RMSD 77.00% / PB-valid 60.00% and RMSD 77.50% / PB-valid 60.50%. A 0.50 pp drift
   with the seed held constant, attributable to fp16 inference and dataloader worker
   ordering on GPU.
3. **Environment** — ours vs the authors: python 3.13 vs 3.11, CUDA 12.8 vs 11.6,
   RDKit 2026.x vs 2024.09.1, and pure-PyTorch layernorm/softmax instead of the fused
   CUDA kernels. 0.28 pp aggregate.

The environment term is the *smallest* of the three. That is the headline: our deviation
from the authors is smaller than the deviation Uni-Mol produces against itself by
changing one integer.

## Status

The baseline is established and the pipeline is trusted. The project proceeds to the
pre-registered tool claim: apply the repair operator to the 718 regenerated poses and
test against the three baselines with a paired per-target sign test.
