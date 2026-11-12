# Don't let one unalignable target abort the whole alignment run

Fixes the crash described in #ISSUE.

## What happens today

`run_structure_alignment_v2` builds `predicted_pocket` as residues within 10 Å of the
predicted ligand. When a method places the ligand further than 10 Å from every residue
the selection is empty and `cmd.align` raises `pymol.CmdException`. Nothing catches it,
so `main()` dies and every target after the failing one is never processed — while the
`*_aligned.sdf` files already written to disk form a plausible-looking partial result.

## What this changes

Two guards, following the convention already in the file (the commented-out
OpenStructure block above the call site assigns `100.0` on failure):

1. **`run_structure_alignment_v2`** — the per-reference-ligand body is wrapped in
   `try/except` with `continue`. One unalignable reference ligand no longer discards the
   others for that target.
2. **`main`** — the call is wrapped, assigning `best_aligned_rmsd = 100.0` on failure, so
   the target scores as the failure it is and the loop continues.
3. One extra line, `Aligned {n} / {total} targets`, so a truncated run can't be mistaken
   for a complete one.

The diff looks larger than it is: the `try` block reindents the loop body.
`git diff -w` is **14 added lines, nothing removed**.

## Verification

Calling the real `run_structure_alignment_v2` before and after the change, on a
synthetic three-residue protein and a two-atom ligand:

| Case | Before | After |
|---|---|---|
| predicted ligand inside the pocket | `0.3741657195614536` | `0.3741657195614536` |
| predicted ligand 50 Å outside | `pymol.CmdException` — run dies | `inf` — target scores as a failure |

Successful alignments are unchanged to the last decimal place. The test script is in the
issue if you want to run it yourself; it needs no benchmark data.

## Note

A target whose ligand lands far outside the pocket should score as a failure. The
intent here is only to stop it taking the rest of the benchmark with it.
