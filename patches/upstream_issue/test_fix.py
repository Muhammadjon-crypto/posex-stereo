"""End-to-end check of the alignment guard, using PoseX's own function.

Case A: predicted ligand inside the pocket  -> finite RMSD (must still work).
Case B: predicted ligand 50 A away          -> upstream raises pymol.CmdException and
                                               kills the run; patched returns inf and
                                               the caller scores the target as a failure.
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "cataai", "posex", "scripts"))
import complex_structure_alignment as m  # noqa: E402

PROT = "".join(
    f"ATOM  {i:5d}  {n:<3s} ALA A{r:4d}    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00"
    f"           {n[0]}\n"
    for i, (n, r, x, y, z) in enumerate(
        [(n, r, 1.5 * r + o, 1.2 * r, 0.0)
         for r in range(1, 9)
         for n, o in (("N", 0.0), ("CA", 0.5), ("C", 1.0), ("O", 1.3))], 1)
)

LIG = """ligand
  repro

  2  1  0  0  0  0  0  0  0  0999 V2000
{x1:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0
{x2:10.4f}{y:10.4f}{z:10.4f} C   0  0  0  0  0  0  0  0  0  0  0  0
  1  2  1  0
M  END
$$$$
"""

d = tempfile.mkdtemp()


def write(name, text):
    p = os.path.join(d, name)
    open(p, "w").write(text)
    return p


prot = write("protein.pdb", PROT + "END\n")
ref = write("reference_ligands.sdf", LIG.format(x1=6.0, x2=7.2, y=5.0, z=1.0))
near = write("near_ligand.sdf", LIG.format(x1=6.3, x2=7.5, y=5.2, z=1.1))
far = write("far_ligand.sdf", LIG.format(x1=56.0, x2=57.2, y=55.0, z=51.0))

for label, lig in (("A: ligand in the pocket", near), ("B: ligand 50 A away", far)):
    try:
        r = m.run_structure_alignment_v2(prot, lig, prot, ref)
        print(f"{label:28s} -> returned {r}")
    except Exception as e:
        print(f"{label:28s} -> RAISED {type(e).__module__}.{type(e).__name__}: {e}")
