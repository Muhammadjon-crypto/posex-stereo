"""Minimal reproduction of the PoseX alignment abort.

Builds a three-residue "protein", a reference ligand sitting on it, and a predicted
ligand placed 50 A away, then runs exactly the selection/align sequence used by
scripts/complex_structure_alignment.py::run_structure_alignment_v2.
"""
import os
import tempfile
from pymol import cmd

PROT = """\
ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N
ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C
ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C
ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O
ATOM      5  N   ALA A   2       3.332   1.550   0.000  1.00  0.00           N
ATOM      6  CA  ALA A   2       3.970   2.850   0.000  1.00  0.00           C
ATOM      7  C   ALA A   2       5.480   2.700   0.000  1.00  0.00           C
ATOM      8  O   ALA A   2       6.000   1.580   0.000  1.00  0.00           O
ATOM      9  N   ALA A   3       6.180   3.830   0.000  1.00  0.00           N
ATOM     10  CA  ALA A   3       7.630   3.880   0.000  1.00  0.00           C
ATOM     11  C   ALA A   3       8.200   5.290   0.000  1.00  0.00           C
ATOM     12  O   ALA A   3       7.450   6.260   0.000  1.00  0.00           O
END
"""

LIG = """\
ligand
  repro

  2  1  0  0  0  0  0  0  0  0999 V2000
{x1:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0
{x2:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
"""

d = tempfile.mkdtemp()
prot = os.path.join(d, "protein.pdb")
open(prot, "w").write(PROT)

near = os.path.join(d, "reference_ligand.sdf")
open(near, "w").write(LIG.format(x1=4.0, x2=5.5, y=3.0, z=3.0))

# the predicted ligand: 50 A away from every residue, which is what a docking
# method occasionally produces and what the real benchmark contains.
far = os.path.join(d, "predicted_ligand.sdf")
open(far, "w").write(LIG.format(x1=54.0, x2=55.5, y=3.0, z=3.0))

cmd.reinitialize()
cmd.set("retain_order", 1)

cmd.load(prot, "reference_protein")
cmd.load(near, "reference_ligand")
cmd.select("reference_pocket",
           "br. (%reference_protein and name CA+C+N) w. 10.0 for (%reference_ligand and not h.)")

cmd.load(prot, "predicted_protein")
cmd.load(far, "predicted_ligand")
cmd.select("predicted_pocket",
           "br. (%predicted_protein and name CA+C+N) w. 10.0 for (%predicted_ligand and not h.)")

print("atoms in reference_pocket:", cmd.count_atoms("reference_pocket"))
print("atoms in predicted_pocket:", cmd.count_atoms("predicted_pocket"))

cmd.align("predicted_pocket", "reference_pocket")
print("align returned without raising -- not reproduced")
