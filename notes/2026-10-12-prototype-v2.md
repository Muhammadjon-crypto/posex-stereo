# Repair operator v2 — clears the pre-registered bar

                              v1          v2
    centres corrected      25/34       31/34
                          (73.5%)     (91.2%)      threshold 80%
    cases fully repaired    9/18       15/18
    median pose shift      0.425 A     0.513 A

Measured on the same synthetic epimer benchmark: 8 drug-like molecules, 18 damage cases,
34 inverted centres.

## What changed

**Subtree-reflection seeding.** v1 seeded by exchanging the *coordinates* of the two
lightest substituents at an inverted centre. That flips the chiral volume but destroys the
bond lengths — a carbon lands at a hydrogen's distance — so the optimiser spent its budget
repairing the seed rather than inverting the centre, and stalled with one centre still
wrong in nearly every failure.

v2 exchanges the *directions* of two substituents about the centre while preserving each
one's own bond length, and carries each substituent's entire subtree along rigidly (a
rotation taking one bond direction onto the other). Every bond length is exact by
construction and the seed lands inside the correct chiral basin.

**Multi-start.** All six substituent pairs at a centre are candidate swaps. v2 tries the
cheapest few (smallest combined subtrees) and keeps whichever solution satisfies every
constraint with the least displacement.

**Two-stage weight schedule.** Chirality weight high until the signs are right, then
lowered for a second pass that recovers displacement without losing the inversion.

## The failures are now a characterised class, not noise

All three residual failures are the same molecule: the quaternary carbon fused inside
morphinan's polycyclic system. v2 detects these rather than attempting them — `subtree()`
reports when a walk from one substituent reaches another substituent of the same centre,
which means the two sit in a common ring and no rigid swap exists, because moving one
drags the other.

Those centres are returned in `info["ring_constrained"]` and left alone.

**Excluding ring-fused centres, v2 corrects 31/31 — every centre for which a rigid
subtree swap exists.**

This is the honest shape of the method's domain: a post-hoc operator can invert a
stereocentre whose substituents can move independently, and cannot invert one whose
inversion would require the ring system to pass through itself. A tool that declines a
case it cannot solve is more useful than one that returns a distorted structure, and the
limitation is now reported rather than discovered later.

## Still not shown

Synthetic epimers of eight molecules, no protein, not PoseX targets. The pre-registered
claim remains untested until this runs on real Uni-Mol poses in a pocket, where the
protein-clash term matters and the ligands are larger and more varied.
