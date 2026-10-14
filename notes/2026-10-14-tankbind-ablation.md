# Clash-term ablation: separating two mechanisms on TankBind

Date: 2026-10-14. Run because the TankBind headline could not be attributed to
stereochemistry on the evidence available, and the right response to that is an
experiment rather than an argument.

## Setup

The same frozen operator, one term switched off: `w_prot = 0`, removing the receptor
clash penalty. Everything else identical — same weights, margins, cutoffs, same
stereochemistry reference, same 718 targets.

## Result

| variant | RMSD ≤ 2 Å | PB valid | chirality PASS | PoseX success |
|---|---|---|---|---|
| raw | 16.85% | 5.43% | 62.95% | 3.76% |
| repair, `w_prot=60` | 17.27% | 17.97% | **99.72%** | **7.52%** |
| repair, `w_prot=0` | 16.99% | 6.82% | **99.72%** | 4.46% |

| comparison | gained | lost | p |
|---|---|---|---|
| `w_prot=60` vs raw | 27 | 0 | 1.49e-08 |
| `w_prot=0` vs raw | 5 | 0 | **0.0625 — not significant** |
| `w_prot=60` vs `w_prot=0` | 23 | 1 | 2.98e-06 |

## What it separates

**Stereochemistry repair is independent of the clash term.** Chirality failures go
266 → 2 in *both* configurations, identically. The mechanism this project is about
transfers to TankBind with no retuning, and the clash term plays no part in it.

**On TankBind, stereochemistry repair alone converts 5 targets, and that is not
significant.** The other 23 come from the clash term. The per-check counts are
unambiguous:

| check | raw | `w_prot=60` | `w_prot=0` |
|---|---|---|---|
| tetrahedral_chirality | 266 | 2 | 2 |
| minimum_distance_to_protein | 610 | 405 | **613** |
| volume_overlap_with_protein | 352 | 249 | **359** |

With the clash term off, protein-distance failures sit at 613 against raw's 610 — no
improvement at all. The +3.76 pp headline is therefore **two mechanisms**, and the one
carrying it is not the one the project is about. It is reported separately from here on,
exactly as topology restoration is.

## The pre-registration was right; the self-criticism was wrong

`2026-10-14-prereg-tankbind.md` predicted **+0.56 pp, about 4 targets**, from counting
the targets failing on stereochemistry alone. When the headline came in at +3.76 pp this
was recorded as a prediction wrong by sevenfold.

The ablation gives **5 targets** for stereochemistry alone. The prediction was accurate
for the quantity it predicted. What it did not anticipate was a second mechanism riding
along inside the same operator. The earlier note's claim to have been "wrong by 7x" is
itself withdrawn: the arithmetic was sound, the attribution was not.

## The clash term is pure cost on pose fidelity

| | median shift | ring flatness | bond angles | internal energy |
|---|---|---|---|---|
| raw | — | 109 | 35 | 222 |
| `w_prot=60` | **1.349 Å** | 166 | 59 | 209 |
| `w_prot=0` | **0.424 Å** | 127 | 38 | 194 |

With the clash term off the operator **passes** the pre-registered ≤0.5 Å fidelity
criterion, and internal geometry is better than raw on internal energy. The fidelity
failure reported in `2026-10-14-tankbind-result.md` is caused by one identifiable term,
not by chirality repair being clumsy on strained poses — which was the hypothesis offered
there, and is now superseded.

This is a genuine trade-off with a named knob: on a method whose poses clash,
`w_prot` buys validity at roughly 3.2x the pose displacement. It should be exposed as a
user-facing setting rather than a constant, and its default is clearly wrong for
clashing methods.

## Honest summary for TankBind

* The stereochemistry mechanism **transfers**: 70.97% → 0.28% chirality failure, frozen
  operator, different architecture, different conformer source.
* On this method the stereochemistry fix alone does **not** significantly improve PoseX
  success, because TankBind's binding failure is elsewhere — 610 of 718 poses clash.
* The headline gain is mostly a separate clash-relief effect, now measured and reported
  as its own contribution.
* The achiral control holds on both methods: 0 of 356 Uni-Mol and 0 of 331 TankBind
  achiral targets moved; all 27 gained TankBind targets are chiral.
