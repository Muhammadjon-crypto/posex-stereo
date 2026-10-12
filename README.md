# posex-stereo

Stereochemistry in protein-ligand pose prediction: a cross-method analysis of the
PoseX benchmark, and a post-hoc repair operator for methods that predict ligand
coordinates directly.

## Layout

- `data/posex_results/` — the 144 per-target PoseBusters result tables released by the
  PoseX authors (24 methods x {PoseX self-dock, PoseX cross-dock, Astex Diverse} x
  {no post-processing, OpenMM relaxation}). Retrieved from the authors' public Drive
  folder; see `data/drive_manifest.tsv` for file IDs and `data/posex_results.sha256`
  for checksums.
- `scripts/stereo_table.py` — cross-method analysis.
- `results/cross_method_table.tsv` — per (benchmark, condition, method) metrics.
- `notes/` — classification basis, pre-registration, running log.

## Data provenance

PoseX: Jiang et al., ICLR 2026, "PoseX: AI Defeats Physics-based Methods on Protein
Ligand Cross-Docking". Code MIT; dataset CC-BY 4.0. Results tables are the authors'
own published per-target output, not recomputed here.
