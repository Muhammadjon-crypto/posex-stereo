# Output parameterisation of the 24 PoseX methods

Classification rule, fixed before measurement:

**CARTESIAN** — the method emits ligand atom coordinates directly. Nothing in the
output representation ties the result to the stereochemistry of the input molecule,
so a stereocentre can be emitted with either handedness.

**CONFORMER** — the method emits a rigid-body placement and/or torsion angles applied
to a pre-built 3D conformer. Tetrahedral chirality is a topological property of that
conformer and cannot be changed by rotation, translation or torsional rotation, so it
is preserved by construction. A double bond *can* be flipped if the search treats it
as rotatable, which is why E/Z stereochemistry is not protected the same way.

| method | class | basis |
|---|---|---|
| alphafold3, boltz, boltz1x, chai, protenix | cartesian | AF3-style all-atom diffusion over raw coordinates |
| rfaa, neuralplexer | cartesian | all-atom co-folding, direct coordinate output |
| unimol | cartesian | Uni-Mol Docking V2 predicts ligand coordinates directly |
| tankbind | cartesian | predicts an interaction distance map, coordinates solved from it |
| fabind | cartesian | direct coordinate regression |
| deepdock | cartesian | coordinates optimised against a learned statistical potential |
| glide, gnina, autodock, moe, ifd, DS | conformer | classical docking: rigid-body pose + torsion search over a prepared conformer |
| interformer | conformer | energy-model pose optimisation over a prepared conformer |
| diffdock, diffdock_l, diffdock_pocket | conformer | diffusion over translation, rotation and torsion angles — NOT over coordinates |
| surfdock | conformer | surface-conditioned diffusion over rigid-body + torsion degrees of freedom |
| equibind | conformer | keypoint alignment mapped back onto the input conformer |
| dynamicbind | conformer | rigid-body + torsion parameterisation |

DiffDock is the discriminating case: it is a diffusion model, so it tests whether the
relevant variable is "diffusion vs not" or "coordinates vs torsions". It parameterises
by torsions and shows conformer-like behaviour, which favours the latter.

Boltz-1x is the second discriminating case: same Cartesian architecture as Boltz-1 but
explicitly engineered for physical validity. If it behaves like Boltz-1 the failure is
inherent to the representation; if it behaves better the failure is representational
but correctable. It is correctable.

Entries still to be verified line-by-line against each paper before the result is
written up: deepdock, interformer, dynamicbind, equibind.
