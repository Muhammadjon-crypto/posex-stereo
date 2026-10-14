# Pre-registration: TankBind transferability test

Date: 2026-10-14. **Written before any TankBind pose from our run has been scored.**
Our run is 60/718 complete at the time of writing; nothing below is informed by it.

Model-agnosticism is this project's central claim and currently rests on n = 1 (Uni-Mol).
TankBind is the pre-registered second method. This note fixes what the test is, and what
would count as failing it, in advance.

## The operator is frozen

Every weight, margin and cutoff stays exactly at its Uni-Mol value: `w_disp=1.0`,
`w_stiff=60`, `w_far=40`, `w_prot=60`, `w_chi_hi=400`, `w_chi_lo=120`, `w_ez_hi=400`,
`w_ez_lo=120`, `w_plan=80`, `ez_margin=2.5`, `prot_cut=3.0`. **No retuning for TankBind.**
Tuning per method would destroy the thing being measured — whether the mechanism transfers.

The one necessary difference is the stereochemistry reference. Uni-Mol repositions the
conformer it is handed, so `<ID>_ligand_start_conf.sdf` is its reference. TankBind builds
its own conformer with RDKit from the ligand SMILES and writes its pose from that, so its
reference is `rdkit/<ID>_ligand.sdf`. Using start_conf would compare against a different
embedding and atom order; using the crystal ligand would be using the answer.

## What the published numbers say to expect

From the archived PoseX result table, TankBind self-docking, no post-processing:

| | TankBind | Uni-Mol |
|---|---|---|
| RMSD ≤ 2 Å | 16.85% | 75.35% |
| PB valid | 6.13% | 73.26% |
| PoseX success | 4.18% | 60.31% |
| chirality failure (chiral targets) | **71.51%** | 65.6% |

**TankBind is a weak method on this benchmark**, and that bounds what this experiment can
show on the headline metric. Of its 121 poses with RMSD ≤ 2 Å, 30 already succeed and only
**4 fail on stereochemistry alone**. The binding constraint is elsewhere: 80 of those 121
fail `minimum_distance_to_protein`. Uni-Mol offered 86 recoverable targets; TankBind
offers 4.

So the PoseX-success gain here is capped at roughly +0.56 pp by arithmetic, before any
code runs. That is stated now so that a small number later is read as a prediction met,
not a disappointment explained away.

## Criteria

**Primary — does the mechanism transfer?**
Chirality failure on chiral targets falls from ~71.5% to **≤ 5%** after repair, measured
by InChI `/t` against TankBind's own RDKit reference.

**Harm.** ≤ 2% of previously-passing targets broken.

**Pose fidelity.** Median heavy-atom shift ≤ 0.5 Å.

**Secondary, expected small.** PoseX success change, bounded at about 4 targets. Reported
whatever it is, including if it is zero or negative.

**Kill criterion.** If chirality failure after repair remains **above 20%**, the operator
does not transfer across methods, and that is reported as a negative result — not
reframed, not retuned until it passes.

## A reproduction check that comes first

Before any repair number is believed, our TankBind run must reproduce the published
behaviour. The published chirality failure on chiral targets is 71.51%. If our raw run
lands far from that, the pipeline is wrong and every downstream number is suspect. This
is the same gate applied to Uni-Mol in `2026-10-13-gate-resolved.md`, where the measured
noise floor was ~1.5 pp from seed alone; the same tolerance is not assumed to carry over
to a different method, so a discrepancy will be investigated rather than excused.
