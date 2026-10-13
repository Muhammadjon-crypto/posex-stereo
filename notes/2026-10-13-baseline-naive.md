# Baseline 3: naive re-embed-and-align

Date: 2026-10-13. Confirmatory — baseline 3 of three named in the pre-registration.

## What it is

The obvious cheap alternative to a repair operator, and the first thing a referee
proposes. If a predicted pose has the wrong handedness, discard its internal geometry:
generate a fresh conformer from the input ligand — which carries correct stereochemistry
by construction — and rigid-body align it onto the predicted pose.

It is guaranteed to fix stereochemistry. So the question was never whether it works, but
what it costs.

## How it was run

Steelmanned on purpose, so the comparison is not a straw man:

* 20 ETKDGv3 conformers per target, MMFF-optimised, and the one that aligns **closest to
  the predicted pose** is kept. Judged at its best, not on one embedding.
* Stereochemistry read from the input ligand's own 3D coordinates before embedding, so
  the fresh conformers reproduce it rather than being left undefined.
* Applied to exactly the 147 detector-positive targets the repair operator acted on;
  all other 571 targets pass through as raw, byte for byte. Both operators therefore see
  identical inputs and the comparison isolates the operator, not the trigger.
* Atom order is shared between pose and input ligand (verified 718/718), so the
  alignment atom map is the identity.

Result: 147/147 stereochemically correct. Zero embedding or alignment failures.

Scored through PoseX's own extract → align → PoseBusters chain, same as raw and repaired.

## Result — all 718 self-docking targets

| variant | RMSD ≤ 2 Å | PB valid | chirality | PoseX success |
|---|---|---|---|---|
| raw | 75.35% | 73.26% | 79.11% | 60.31% |
| naive re-embed | 73.82% | 79.94% | 99.30% | 64.62% |
| **repair** | 74.93% | **91.23%** | 99.30% | **70.75%** |

PoseX success = RMSD ≤ 2 Å **and** all 25 PoseBusters checks passing.

Exact McNemar on PoseX success:

| comparison | gains | loses | p |
|---|---|---|---|
| naive vs raw | 32 | 1 | 7.9e-09 |
| repair vs raw | 76 | 1 | 1.0e-21 |
| **repair vs naive** | **46** | **2** | **8.4e-12** |

The naive baseline is **not** a straw man — it beats raw output by 4.31 pp, significantly.
It is simply beaten by 6.13 pp.

On the 147 targets both operators acted on, PoseX success: raw 1.36%, naive 22.45%,
repair 52.38%.

## Why it loses — the mechanism, not an assertion

Per-check failure rates on those 147 targets:

| check | raw | naive | repair |
|---|---|---|---|
| tetrahedral_chirality | 98.6% | **0.0%** | **0.0%** |
| bond_lengths | 0.7% | 0.0% | 2.7% |
| bond_angles | 0.7% | 0.0% | 2.0% |
| internal_steric_clash | 1.4% | 0.0% | 5.4% |
| aromatic_ring_flatness | 0.0% | 0.0% | 3.4% |
| internal_energy | 0.0% | 0.0% | 2.7% |
| **minimum_distance_to_protein** | 10.2% | **66.0%** | **2.7%** |
| volume_overlap_with_protein | 4.1% | 15.6% | 3.4% |

The two operators fail in **opposite directions**, and both failures are exactly what
their formulations predict:

* **Naive** has flawless internal chemistry — 0% on every bond, angle, clash, flatness
  and energy check, because it is a freshly MMFF-optimised conformer. And it rams the
  ligand into the protein: 66.0% fail minimum distance to protein, against raw's 10.2%.
  A fresh conformer rigid-body aligned onto a pose has no knowledge of the pocket. It
  buys correct chirality with a steric clash.
* **Repair** keeps the ligand in the pocket — it *improves* minimum distance to protein
  over raw (10.2% → 2.7%), because the receptor clash term is in its objective — and pays
  for it in mild internal strain: steric clash 5.4%, ring flatness 3.4%, bond lengths
  2.7%, internal energy 2.7%, all above raw.

Pose damage on the acted-on targets:

| | median ΔRMSD | mean | worst | pushed past 2 Å |
|---|---|---|---|---|
| naive | +0.083 Å | +0.145 Å | +2.26 Å | 13 |
| repair | −0.006 Å | +0.000 Å | +1.54 Å | 3 |

Naive breaks four times as many previously-correct poses.

## What this says about the method

The gain is not "stereochemistry gets fixed" — the naive baseline also fixes
stereochemistry, perfectly, for free. The gain is **fixing stereochemistry without
leaving the pocket**, and that is attributable to a specific term in the objective rather
than to the idea of post-hoc repair in general.

## Known weakness, stated plainly

Repair's internal-geometry checks are all *worse* than raw: steric clash 1.4% → 5.4%,
ring flatness 0.0% → 3.4%, internal energy 0.0% → 2.7%, bond lengths 0.7% → 2.7%. The
operator restrains 1-2 and 1-3 distances to the input pose but has no angle, torsion or
planarity term, so inverting a centre can leave a ring slightly puckered or an aromatic
system slightly bent. This costs real targets and is the clearest next improvement:
adding planarity and torsion restraints should recover part of the remaining 8.77%
PB-invalid.

This is also the honest counterweight to the headline: repair does not dominate naive on
every axis. It dominates on the joint metric and on pocket geometry, and loses on
internal strain.

## Reproduce

    python3 stereofix/naive_baseline.py     # writes poses_naive/ + naive_log.csv
    scripts/score_naive.sh                  # PoseX extract -> align -> PoseBusters
    python3 stereofix/compare_three.py      # three-way paired table
