# Pre-registration: Astex Diverse Set, the held-out test

Date: 2026-10-28. **Written and committed before any Astex pose exists.** The Astex
Diverse Set (85 targets) has not been touched by this project in any form; that it was
untouched as of today is already on record in
`notes/2026-10-28-prereg-v21-aromatic.md`, written earlier the same day.

## Why this set matters more than another benchmark

Every result so far was produced on data that influenced the operator. v2's weights were
set on Uni-Mol self-docking. v2.1's aromatic term was added **because of a failure seen in
cross-docking results** -- test data. Even with the term's weight fixed by analogy and
never tuned, the decision to add it at all came from looking at outcomes.

Astex is the only set where that is not true. It is therefore the only out-of-sample
evidence this project can produce, and it is spent once.

## No published gate is available, and what replaces it

Every previous set was gated by reproducing the published PoseX numbers before any repair
number was believed. That is not possible here: the PoseX paper's per-method Astex table
is not available to this project (the README carries no results table, and the arXiv page
is not reachable from this environment). Reporting a reproduction gate against numbers
recalled from memory would be worse than reporting none.

What stands in its place:

1. The pipeline is identical to the one already gated **three times** -- Uni-Mol
   self-dock, TankBind self-dock (98.89% per-target agreement), TankBind cross-dock
   (98.33%). Nothing about extraction, alignment or scoring differs for Astex.
2. The claim being tested is a **paired raw-vs-repaired comparison on the same 85
   targets**, which does not depend on matching any published absolute number.

This is a real weakening and is reported as one. If the published Astex table becomes
available later, the gate should be run retrospectively.

## What is run

TankBind on all 85 targets, then repair with **v2.1** and, for comparison, **v2**. Both
operators frozen; no weight, margin or cutoff changes for Astex. Uni-Mol is not run here
because it requires GPU hardware outside this environment.

## Predictions, recorded in advance

1. **Astex behaves like self-docking, not cross-docking.** Its receptors are cognate, so
   raw chirality failure should land nearer TankBind self-dock (37.05% published /
   70.97% chiral-target rate on our run) than cross-dock (25.08%).
2. **Chirality failure falls to <= 5% after repair**, as on all three previous sets.
3. **v2 damages aromatic ring flatness; v2.1 does not.** On the displacement pattern
   established across three sets (0.399 A -> 0.7%, 0.646 A -> 5.7%, 1.352 A -> 8.1%),
   TankBind's large median shift should put v2's ring damage in the several-percent range
   and v2.1's at or near zero.
4. **PoseX success rises**, by an amount too imprecise to predict at n = 85 and reported
   with that caveat rather than leaned on.

## Criteria

* **Primary.** Chirality failure on chiral targets <= 5% after repair.
* **Harm.** Reported on all three denominators (previously-passing success, PB-valid,
  RMSD <= 2 A), because at n = 85 the success baseline will be small and a
  previously-passing denominator may again have no resolution -- the defect found in the
  cross-docking pre-registration.
* **Fidelity.** Median heavy-atom shift <= 0.5 A, expected to fail for TankBind as it did
  on both previous TankBind sets.
* **Kill criterion.** Chirality failure above 20% after repair means the mechanism does
  not generalise out of sample, reported as a negative result.

## Commitment

This set is reported whatever it shows. A null or negative Astex result is the single
most informative outcome this project can produce, and it is not re-run, re-scoped or
supplemented with a second operator version if the first one disappoints.
