# TankBind transferability — result, with a confound I did not predict

Date: 2026-10-14. Confirmatory against `2026-10-14-prereg-tankbind.md`, with the operator
frozen at its Uni-Mol settings. No weight, margin or cutoff was changed.

## Headline

| | raw | repaired | change |
|---|---|---|---|
| chirality PASS | 62.95% | **99.72%** | +36.77 pp |
| PB valid | 5.43% | 17.97% | +12.53 pp |
| PoseX success | 3.76% | **7.52%** | +3.76 pp |
| RMSD ≤ 2 Å | 16.85% | 17.27% | +0.42 pp |

Gained 27 targets, lost 0. Exact McNemar **p = 1.49e-08**.
RMSD ≤ 2 Å: 119 kept, 2 broken, 5 newly good.

## Pre-registered criteria

| criterion | threshold | result | |
|---|---|---|---|
| chirality failure | ≤ 5% | **0.28%** | PASS |
| harm | ≤ 2% | 2/121 = 1.65% | PASS |
| pose fidelity | median ≤ 0.5 Å | **1.349 Å** | **FAIL** |
| PoseX success | ~+0.56 pp predicted | +3.76 pp | exceeded |
| kill criterion | >20% chirality failure | 0.28% | not triggered |

## The prediction was wrong, and the reason is a confound

The pre-registration put a ceiling of about **+0.56 pp** on PoseX success, reasoning that
only the 4 targets failing on stereochemistry *alone* could convert. The actual gain was
**+3.76 pp**, roughly seven times that. The per-check breakdown says why:

| check | raw | repaired | delta |
|---|---|---|---|
| tetrahedral_chirality | 266 | 2 | **−264** |
| minimum_distance_to_protein | 610 | 405 | **−205** |
| volume_overlap_with_protein | 352 | 249 | −103 |
| minimum_distance_to_organic_cofactors | 174 | 121 | −53 |
| minimum_distance_to_inorganic_cofactors | 61 | 31 | −30 |
| double_bond_stereochemistry | 27 | 12 | −15 |
| internal_energy | 222 | 209 | −13 |
| aromatic_ring_flatness | 109 | **166** | +57 |
| bond_angles | 35 | 59 | +24 |
| bond_lengths | 63 | 84 | +21 |
| internal_steric_clash | 327 | 346 | +19 |

**The receptor clash term is doing as much work as the chirality term.** TankBind's
dominant failure mode is driving ligands into the protein — 610 of 718 fail minimum
distance to protein — and the operator's `w_prot` term relieves that as a side effect of
being told to keep the ligand out of the receptor.

So the +3.76 pp is **not** attributable to stereochemistry repair alone. Part of it is a
clash fix wearing a stereochemistry label. This is stated plainly because the project's
claim is specifically about stereochemistry, and a headline number that partly comes from
somewhere else is the kind of thing a referee finds and the author should have.

On Uni-Mol this confound was excluded by the achiral control: 356 targets with no
stereocentres, exactly 0 moved. **No equivalent control exists for TankBind yet**, and
building one is the first thing to do next — run the operator on TankBind's achiral
targets and report how many move. If achiral TankBind targets also gain, the clash term
is confirmed as a separate contributor and must be reported as its own effect, exactly as
topology restoration is.

## Cost: the fidelity criterion fails

Median pose shift **1.349 Å** against a pre-registered ≤0.5 Å, and 3.4× the Uni-Mol value
of 0.399 Å. Mean 1.670 Å, p90 3.475 Å, max 7.878 Å. The internal-geometry checks degrade
in step: ring flatness 109 → 166, bond angles 35 → 59, bond lengths 63 → 84.

Two contributing factors, the first measured and the second a hypothesis:

* **474 ring-blocked centres**, against 201 for Uni-Mol. Where no rigid subtree swap
  exists, the optimiser must distort rather than reflect.
* TankBind's input geometry is already strained (327/718 fail internal steric clash
  before any repair), and the operator restrains local geometry *to its input*. Fixing a
  centre inside an already-bad pose costs motion. Untested.

RMSD ≤ 2 Å nevertheless improves slightly (+0.42 pp), so the displacement is not
systematically away from the crystal pose — it is large but not directional.

## What this licenses

The mechanism transfers: chirality failure 70.97% → 0.28% on a method the operator was
never tuned for, with a different conformer source, zero retuning. That is the
model-agnosticism claim, and it holds.

What does **not** transfer is the cost. The honest claim is now narrower than
"works on any Cartesian-output method": it works, and it is cheap on methods with clean
local geometry and expensive on methods without.

## Also fixed here

The repair log previously reported `corrected_total` and `ez_corrected` as counts of
*every satisfied* centre and bond, including ones never touched — which is why it claimed
"1063 of 1063 corrected" and "33 E/Z inverted, 67 corrected". Separate `satisfied_*` and
`corrected_*` fields now exist, where corrected counts only centres wrong on input and
right on output.
