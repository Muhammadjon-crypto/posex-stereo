# Topology restoration — a reproducible Uni-Mol output bug

Date: 2026-10-13. **Exploratory.** Not in the pre-registration: found by inspecting
failures, not predicted in advance. Reported separately from the stereochemistry result
and never folded into it.

## The finding

Uni-Mol fails PoseBusters' `molecular_formula` check on 12 of 718 self-docking targets.
Checked against the 144 archived published PoseX result tables:

| | formula failures | of our 12 |
|---|---|---|
| published Uni-Mol | 12 | **12 / 12** |
| every other method (23) | 0–5 | **0 / 12** |

18 of the 24 benchmarked methods have no formula failure at all, and no method other than
Uni-Mol fails any of these 12. Our independent run reproduces the published failure set
**exactly**, which is a second reproduction signal independent of the noise-floor argument
in `2026-10-13-gate-resolved.md`.

Every one of the 12 loses **exactly two hydrogens**, heavy atoms untouched. All are
purines or nucleosides — hypoxanthine, guanine, 8-oxo-dG, IMP analogues — carrying ring
N–H groups.

## Root cause

Diagnosed atom by atom on 8Q6Y_HPA. The bond orders Uni-Mol writes are **identical** to
the input's. The difference is that the input ligand carries `numExplicitHs=1` on the two
ring N–H nitrogens and flags the ring aromatic; the predicted file carries neither, so
RDKit infers zero implicit hydrogen there.

The mechanism is the SDF writer: **aromatic bond type 4 instead of kekulised bonds.**
SDF V2000 has no field for an implicit-hydrogen count, so an aromatic nitrogen's N–H is
unrecoverable on reload. Kekulised output round-trips correctly on all 12.

## The repair

A molecule's identity and protonation state are an **input** to docking, not a
prediction. The method is told which ligand to place; it is not asked to guess its
formula. So the correct output is the input molecule's chemistry with the predicted
coordinates. `topofix.py` templates on `Chem.RemoveHs(start_conf, sanitize=True)` and
substitutes coordinates, writing kekulised with a per-molecule fallback.

This is the same failure mode as the stereochemistry problem in a different coordinate:
information present in the input, destroyed by the output representation, recoverable
post hoc precisely because it never had to be predicted.

**Coordinates are not touched.** RMSD is bit-identical to the input pose, asserted rather
than assumed.

## A failure worth recording

The first version checked `CalcMolFormula` on the in-memory molecule, got 12/12, and was
scored. It gained **exactly zero** — because it was written with `SetKekulize(False)`,
which dropped the hydrogens again on write. The object was right and the artefact was
wrong. The writer now verifies by **reading the file back**, and `write_checked` refuses
to report a restoration it cannot confirm on disk.

A second, separate error compounded it: the result table was read before the rescoring
had finished, so a stale CSV was briefly taken as evidence the fix did not work.

## Result

| | RMSD ≤ 2 Å | PB valid | PoseX success |
|---|---|---|---|
| raw | 75.35% | 73.26% | 60.31% |
| topology only | **75.35%** (bit-identical) | 74.79% | **61.70%** |

`molecular_formula` failures 12 → 0. Gained 10, lost 0, exact McNemar **p = 0.00195**.
(Two of the twelve were failing other checks too, so ten converted.)

Applied on top of stereochemistry repair: 70.75% → **72.28%**, gained 11, lost 0,
p = 0.000977.

## Why this is reported separately

Four of the 12 are achiral and only one was touched by the stereo operator. Folding this
into the stereochemistry number would move achiral targets and destroy the control that
protects that claim — and it does exactly that when combined:

| achiral targets (n = 356) | PoseX success | gained | lost |
|---|---|---|---|
| stereo repair alone | 71.07% → 71.07% | **0** | **0** |
| stereo + topology | 71.07% → 72.19% | 4 | 0 |

The control stays clean only while the two are kept apart. That is the reason for the
separation, not presentation.

Note on the achiral count: 356 here is "no evaluable stereocentre" by the detector in
`posedetect.py`. The 346 used in `2026-10-13-chiral-denominator.md` comes from
`stereocentre_counts.csv`, which counts RDKit stereocentres on the reference ligand. The
two definitions differ slightly and both are stated where used.

## Reproduce

    python3 stereofix/topofix.py poses_seed42 poses_topo topo_log.csv
