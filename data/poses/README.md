# Archived pose sets

Every pose set the benchmark numbers were computed from, so the results can be checked
without a GPU and without this project's cloud environment. Verify with
`shasum -a 256 -c SHA256SUMS.txt` from the repository root.

| archive | n | what it is |
|---|---|---|
| `poses_seed42.zip` | 718 | Uni-Mol Docking V2 raw output, seed 42. The GPU run. Everything else is derived from it. |
| `poses_repaired.zip` | 718 | after the stereochemistry repair operator (`stereofix/repair_poses.py`) |
| `poses_naive.zip` | 718 | after the naive re-embed-and-align baseline (`stereofix/naive_baseline.py`) |
| `poses_topo.zip` | 718 | after topology restoration applied to the raw poses (`stereofix/topofix.py`) |
| `poses_both.zip` | 718 | after repair, then topology restoration |

`poses_seed42.zip` is the one that matters most: it is the only artefact here that needed
a GPU, and regenerating it means re-running Uni-Mol. The other four are reproducible on a
laptop in minutes from it plus the PoseX dataset.

Scored result tables are in `../../results/archive_results.zip`, with the exact package
versions used in `../requirements_pinned.txt`.

## Reproducing a number from scratch

1. Get the PoseX dataset (`posex_set.zip`) from the PoseX release and extract it.
2. Unzip `poses_seed42.zip`.
3. Run an operator, e.g.
   `python3 stereofix/repair_poses.py` (writes a repaired pose set).
4. Score through PoseX's own chain: `extract_model_output.py` ->
   `complex_structure_alignment.py` -> `calculate_benchmark_result.py`.
   `scripts/score_naive.sh` shows the exact invocation.
5. Compare with `stereofix/compare_three.py`.
