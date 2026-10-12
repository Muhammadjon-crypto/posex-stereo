# Repair operator v1 — first measured result

## Formulation

Minimise displacement from the predicted pose, subject to correct signed chiral volume
at every tetrahedral stereocentre, with 1-2 and 1-3 distances restrained to the input
pose's own values and intramolecular non-bonded pairs held apart. Solved with L-BFGS-B
on Cartesian coordinates. No access to the generating model is required.

## A damage model that was wrong, and the result it produced

The first test harness inverted a stereocentre by exchanging the coordinates of two
substituents. That does flip the chiral volume, but it also produces a 1.10 A
carbon-carbon bond and a 1.53 A carbon-hydrogen bond. No predictor emits that. The
operator restrains local geometry to its input, so it correctly preserved the
corruption and scored 9/16.

The diagnosis was only possible because the chiral volume and the RDKit CIP code
disagreed: the operator hit its geometric target exactly (sign matched, |V| ~ 8.2,
not flattened) while RDKit still read the old handedness. Printing the bond lengths
showed why. Recorded here because the first number was an artefact of the test, not a
property of the method, and the distinction matters.

## Corrected damage model

Build the epimer: flip the chiral tags, embed with ETKDGv3, MMFF-optimise, then
rigid-body superimpose onto the true pose. Chemically valid geometry throughout, wrong
configuration, same position in the pocket. This is what a Cartesian-output model
actually produces.

## Result (8 drug-like molecules, 18 damage cases, 34 inverted centres)

    stereocentres corrected          25/34   (73.5%)
    cases fully repaired              9/18
    cases with a single inverted centre  6/8  (75%)
    median heavy-atom RMSD shift from the input pose   0.425 A
    max per-atom displacement          1.5 - 3.0 A

Below the 80% pre-registered recovery threshold. v1 does not pass as written.

## Where it fails

Failures are concentrated, not scattered:

- **morphinan-frag** fails on every case including a single flip. The centre is a
  quaternary carbon inside a fused polycyclic system. Inverting it requires the ring
  system to pass through itself; local displacement cannot do it. This may be a real
  limit of the approach rather than an optimiser failure, and needs to be characterised
  rather than tuned away.
- **ritonavir-frag** fails on a single flip with max displacement only 1.76 A, i.e. the
  optimiser stopped early. That is a local minimum, not a geometric impossibility.
- Nearly every failure leaves exactly ONE centre wrong, so the solver is reaching a
  partial solution and stalling.

## v2 directions, in order of expected value

1. Better seeding. Currently the two lightest substituents are exchanged. The right
   move is to reflect the smallest substituent subtree through the plane of the other
   three, which lands much closer to the correct basin.
2. Multi-start with several seeds, keep the lowest-displacement solution that satisfies
   every constraint.
3. Two-stage schedule: chirality weight high until all signs are correct, then relax it
   and re-minimise displacement.
4. Ring-aware handling, or an explicit refusal to attempt ring-fused quaternary centres
   with a reported reason. A tool that declines a case it cannot solve is more useful
   than one that returns a distorted structure.

## What this does not yet show

Nothing here touches the real benchmark. These are synthetic epimers of eight molecules,
not PoseX targets, and there is no protein in the test. The pre-registered claim stands
untested until regenerated Uni-Mol poses exist and clear the reproduction gate.

---

# Run log — Uni-Mol self-docking baseline, 2026-10-11

Kaggle, 2x Tesla T4, python 3.13.15, torch 2.11.0+cu128.

- Uni-Core installed from source with no CUDA extensions. All five fused kernels report
  "not installed corrected" and `HAS_LAYER_NORM` is False, i.e. the pure-PyTorch path.
  The prebuilt wheels only cover py3.8-3.10 / torch2.0 / cu11.x, so this was the
  load-bearing assumption and it held.
- 718 self-docking targets prepared by PoseX's own converter, 0 skipped.
- Smoke test: 5/5 success, 24.8 s/target.
- Full run: 718 poses generated, all 718 reorganised into the extractor's layout.
- **Stage 6 failed**: `prody`, `pdbfixer` and `Bio` were never installed. They are listed
  in PoseX's own `environments/base.yaml` (biopython, prody, posebusters) and
  `environments/relax.yaml` (openmm, openmmforcefields, pdbfixer), which I had not read
  when writing the first notebook. All five are on PyPI.
- Poses are preserved in the committed version's output, so scoring was split into a
  separate notebook (`notebooks/posex_scoring_only.ipynb`) rather than repeating 4.5 h of
  inference.

Note for later: Uni-Mol prints an RMSD per target against the *starting conformer*
(`_ligand_start_conf.sdf`), not the crystal pose. Values of 20-40 A are expected and are
not an error signal.
