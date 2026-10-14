# Getting TankBind to run without the blocked wheel index

Date: 2026-10-14. Infrastructure note, not a result.

TankBind is the pre-registered second method, needed because model-agnosticism is the
project's central claim and it currently rests on n = 1 (Uni-Mol). Getting it running
took a while and the path is worth recording, because the obvious one does not work.

## What blocks the documented install

TankBind's README asks for `conda create -n tankbind_py38 python=3.8`, conda packages
from the `milagraph` channel, and the PyG compiled extensions. In this environment:

* **`data.pyg.org` returns 403.** All prebuilt PyG extension wheels are there. FABind's
  README installs five of them by direct URL, so FABind is blocked the same way.
* **`torchdrug` caps at Python 3.10** (0.2.1 requires `>=3.7,<3.11`; the 0.1.2 that
  FABind pins requires `<3.9`). The container runs 3.13, Kaggle 3.11, Colab 3.12 — so
  none of the obvious hosts work either.
* Conda is not available and the channels it would need are not reachable.

## What works

1. **Python 3.10 via `uv`**, which fetches standalone builds from GitHub (not blocked):
   `uv python install 3.10` → `uv venv --python 3.10 tbenv`.
2. **torch 2.0.1 from PyPI.** (`download.pytorch.org` is blocked, but PyPI carries the
   wheels.)
3. **Compile `torch_scatter` from source** with `MAX_JOBS=1`, `FORCE_ONLY_CPU=1`.
   The job matters: parallel compilation is OOM-killed on this 7 GB box, which is what
   the repeated exit-144 failures were. Single-job takes about five minutes and works.
   `torch_cluster` builds the same way.
4. **Skip `torch_sparse` entirely.** It is only pulled in because
   `torch_geometric==2.1.0` imports it unconditionally; PyG made it optional from 2.4.
   Installing `torch_geometric==2.5.3` removes the requirement. TankBind only uses
   `Data`, `Dataset` and `DataLoader`, whose semantics are unchanged across those
   versions, and its model code calls `torch_scatter` directly, never `torch_sparse`.
   This matters: `torch_sparse` compiled 2 of ~23 sources in 40 minutes single-job,
   which extrapolates to hours. It should have been checked for necessity first.
5. **Pin `numpy<2`.** torch 2.0.1 is built against the NumPy 1.x ABI and silently warns
   `Failed to initialize NumPy: _ARRAY_API not found` otherwise.
6. **p2rank 2.3** from its GitHub release (not blocked); `java` is already present.

Exact versions in `data/tankbind_requirements.txt`.

## Verified

    feature_utils, data, model     import cleanly
    saved_models/self_dock.pt      loads with 0 missing and 0 unexpected keys
    parameters                     1,846,621

The checkpoint ships inside the TankBind repository, so nothing had to be fetched from a
blocked host.

## Why not Boltz-1

Boltz-1 was considered as a substitute because it `pip install`s cleanly and has a higher
chirality failure rate. Its PoseX run script is
`boltz predict ... --use_msa_server --diffusion_samples 5`: it needs an MSA per target
from the public ColabFold server, 718 times, plus roughly nine GPU-hours. That is true of
every co-folding method in the benchmark (Boltz, Chai, Protenix, AF3). TankBind needs no
MSA and is a single GNN forward pass, so it runs here on CPU with no Kaggle quota spent.

The pre-registration is therefore unchanged: TankBind stays the second method.
