# Double-bond (E/Z) stereochemistry — repair v2

Date: 2026-10-13. Exploratory extension; not in the pre-registration.

## Why

v1 repaired tetrahedral centres only. PoseBusters checks double-bond configuration
separately, and a tool claiming to repair *ligand stereochemistry* that silently ignores
half of it is incomplete. In the v1-repaired self-docking set, E/Z is the sole cause of
failure on 4 correctly-placed targets and fails on 9 overall.

## The constraint

Same shape as the chiral volume. For a double bond a=b with heavy substituents s_a, s_b:

    v = X[b] − X[a],   u = X[s_a] − X[a],   w = X[s_b] − X[b]
    f = (v × u) · (v × w) = (v·v)(u·w) − (v·w)(u·v)

f > 0 means the substituents sit on the same side. Only the **sign** is compared, between
the docking input and the pose, using an identical atom quadruple — so no E/Z labelling
convention is needed and CIP priority never enters. The Lagrange-identity form gives a
closed-form gradient, checked against central finite differences: worst relative error
**2.2e-08**.

Seeding is a 180° rotation of one side about the bond axis — the exact analogue of the
tetrahedral subtree reflection, and like it an exact rigid motion: maximum bond-length
change **1.8e-15 Å**. Ring double bonds admit no such rotation and are reported, not
distorted.

Detection validated against PoseBusters on all 718 repaired poses: **9 flagged by
PoseBusters, 9 by this detector, no false positives, no misses.**

## The bug this exposed, and how it was caught

The first version reported every bond fixed by its own sign criterion. Independent
checking against **InChI** — the arbiter PoseBusters actually uses — disagreed:

| | /b (double bond) bad | /t (tetrahedral) bad | fully correct |
|---|---|---|---|
| raw | 7 | 77 | 51 / 134 (38.1%) |
| repair v1 | **8** | 0 | 126 / 134 (94.0%) |
| repair v2, first attempt | 8 | 0 | 126 / 134 |

Zero improvement. Measuring the substituent–substituent torsion across each repaired bond
explained it:

| target | reference | raw | v2 first attempt |
|---|---|---|---|
| 7FHB_GPP | 180.0° | 3.2° | **99.4°** |
| 7Y88_GRG | 0.0° | 179.9° | **80.6°** |
| 8FO4_Y4Q | 180.0° | 1.9° | **101.5°** |
| 8XFI_6L0 | 179.6° | 2.9° | **101.7°** |
| 9GGJ_FUM | 180.0° | 7.1° | **98.7°** |

The bonds were landing at ~90°: maximally twisted, where the configuration is
geometrically ambiguous. InChI correctly refused to assign one and returned `?` or an
empty layer. The operator was not producing the wrong answer — it was producing no answer.

Two causes, both in the objective:

1. `ez_margin = 0.5` was far too small. |f| ≈ |v|²|u||w|·|cos θ| ≈ 3.8·|cos θ|, so at 99°
   the constraint is already satisfied. Raised to 2.5, i.e. within ~45° of planar.
2. No planarity term. Added as the signed volume of (s_a, a, b, s_b) driven to zero,
   which reuses the determinant gradient already in the code.

After both: torsions 179.9°, 0.1°, 179.7°, 179.9°, 179.9°, 179.5°, 0.0°, 0.3°.

## Result (InChI, 154 targets v2 acts on, 134 readable)

| | /b bad | /t bad | fully correct |
|---|---|---|---|
| raw | 7 | 77 | 51 (38.1%) |
| repair v1 | 8 | 0 | 126 (94.0%) |
| **repair v2** | **0** | **0** | **134 (100.0%)** |

v1 made the double-bond layer *worse than raw* (7 → 8): fixing a tetrahedral centre
introduced an E/Z violation on 8JNP_EIA. v2 constrains both simultaneously and that
cannot happen.

Median pose shift 0.399 Å, against v1's 0.381 Å — the planarity term costs a little
displacement, which is the expected trade.

## Known limitation

**7P0Q_U10 shifts 5.42 Å.** Ubiquinone: three flipped double bonds drag a long isoprenoid
tail. Its stereochemistry becomes correct and its pose is almost certainly destroyed. The
operator currently has no rule for declining a repair whose displacement outweighs the
benefit, and it should. Flagged rather than hidden; PoseX scoring will show the cost.

## Not yet scored

These numbers are stereochemical correctness against the input, not PoseX success.
Benchmark scoring of v2 is pending; v1 remains the committed headline result until then.

## Reproduce

    python3 stereofix/ezfix.py                 # gradient + rigid-flip self-test
    python3 stereofix/repair_poses_v2.py       # writes poses_repaired_v2/
