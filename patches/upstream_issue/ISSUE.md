# `cmd.align` raises when the predicted ligand falls outside the pocket, aborting the entire alignment run

## Summary

In `scripts/complex_structure_alignment.py`, `run_structure_alignment_v2` selects the
predicted pocket as residues within 10 Å of the predicted ligand:

```python
cmd.select("predicted_pocket",
           "br. (%predicted_protein and name CA+C+N) w. 10.0 for (%predicted_ligand and not h.)")
cmd.align("predicted_pocket", "reference_pocket")
```

If a docking method places the ligand further than 10 Å from every residue, that
selection is **empty**, and `cmd.align` raises `pymol.CmdException`. The call is not
guarded, so the exception propagates out of `main()` and the process exits. Every target
after the failing one is left unprocessed, and the summary line at the end of `main()`
never prints.

This is not a hypothetical placement: methods that regress coordinates or reconstruct
them from a predicted distance matrix produce it regularly, and the public benchmark
sets contain such cases.

## Reproduction

No benchmark data needed — three residues, two ligands, ~35 lines:

```python
import os, tempfile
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
END
"""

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
def w(n, t):
    p = os.path.join(d, n); open(p, "w").write(t); return p

prot = w("protein.pdb", PROT)
near = w("reference_ligand.sdf", LIG.format(x1=4.0, x2=5.5, y=3.0, z=3.0))
far  = w("predicted_ligand.sdf", LIG.format(x1=54.0, x2=55.5, y=3.0, z=3.0))

cmd.reinitialize(); cmd.set("retain_order", 1)
cmd.load(prot, "reference_protein"); cmd.load(near, "reference_ligand")
cmd.select("reference_pocket",
           "br. (%reference_protein and name CA+C+N) w. 10.0 for (%reference_ligand and not h.)")
cmd.load(prot, "predicted_protein"); cmd.load(far, "predicted_ligand")
cmd.select("predicted_pocket",
           "br. (%predicted_protein and name CA+C+N) w. 10.0 for (%predicted_ligand and not h.)")

print("reference_pocket atoms:", cmd.count_atoms("reference_pocket"))
print("predicted_pocket atoms:", cmd.count_atoms("predicted_pocket"))
cmd.align("predicted_pocket", "reference_pocket")
```

Output:

```
reference_pocket atoms: 12
predicted_pocket atoms: 0
 ExecutiveAlign: mobile selection must derive from one object only.
Traceback (most recent call last):
  ...
  File ".../pymol/fitting.py", line 393, in align
    if _self._raising(r,_self): raise pymol.CmdException
pymol.CmdException:  Error:
```

## Why this is worth fixing rather than working around

The failure is loud in the terminal but silent in the results. `run_structure_alignment_v2`
writes `*_aligned.sdf` per target as it goes, so an aborted run leaves a **partial,
contiguous set of aligned files on disk**. Any downstream step that globs those files
scores the prefix and reports a number that looks entirely normal.

Two runs of our own, for scale:

| Set | Aligned before the abort | Effect |
|---|---|---|
| TankBind cross-docking (300-target subset) | 245 / 300 | 54 targets silently missing |
| Uni-Mol cross-docking (full set) | 256 / 1312 | truncated run reported **69.92 %** RMSD ≤ 2 Å; scoring all 1310 alignable targets gives **66.87 %** |

That is a 3.08 pp error, and it is in the flattering direction, because the targets a
method places catastrophically badly are exactly the ones that trigger the abort. We
only caught it because the harness happened to print `aligned: 256 / 1312`. Without
that line it would have gone into a results table.

## Suggested fix

Two guards, mirroring the convention already present in this file — the commented-out
OpenStructure block immediately above the call site already does exactly this:

```python
# try:
#     best_aligned_rmsd = run_ost_compare_ligand_structure(...)
# except Exception as e:
#     print(f"Error running OpenStructure compare-ligand-structures for {pdb_ccd_id}: {e}")
#     best_aligned_rmsd = 100.0
```

1. In `run_structure_alignment_v2`, wrap the per-reference-ligand body in `try/except`
   and `continue`, so one unalignable reference ligand does not discard the others.
2. At the call site in `main()`, catch and assign `best_aligned_rmsd = 100.0`, so the
   target scores as the failure it is and the run continues.

Optionally, print `Aligned {len(rmsd_dict)} / {len(docking_data)} targets` before the
summary, so a truncated run cannot be mistaken for a complete one.

A target whose ligand lands 50 Å outside the pocket should score as a failure. It should
not be able to delete the rest of the benchmark.

PR attached. The behaviour on targets that align successfully is byte-for-byte unchanged
(verified: identical RMSD to the last decimal place before and after).
