# Patches applied to third-party code

Every modification made to an upstream repository to get it running, recorded here so a
reader can reproduce the environment exactly and judge whether any change could have
affected a result. Nothing in this project modifies a model's weights, features or
numerics; where that was the only available fix, the work stopped instead (see
`notes/2026-10-14-tankbind-running.md` on the 19-vs-20 bond-feature mismatch).

## `posex_tankbind_num_workers.patch`

Applies to [PoseX](https://github.com/CataAI/PoseX), `scripts/run_tankbind/run_tankbind.py`.

Lowers the inference DataLoader from `num_workers=8` to `num_workers=2`. This container
has 2 CPUs, and PyTorch itself warns that 8 workers exceeds what the system can support.

**Cannot affect results.** `shuffle=False` and `batch_size=1`, so the iteration order and
the per-item batches are identical; `num_workers` only controls how many processes
prefetch them. It changes scheduling, not arithmetic.

Apply with:

    git -C <posex-checkout> apply patches/posex_tankbind_num_workers.patch

## Not a patch: the torch._six shim

`scripts/run_tankbind_wrapped.py` restores `torch._six.string_classes` (removed in torch
2.0) before running PoseX's driver, because torchdrug 0.1.2 refers to it in exactly one
place — an `isinstance` check on a buffer *name*. PoseX's and TankBind's own files are
left untouched; the shim lives in this repository's wrapper. Rationale in
`notes/2026-10-14-tankbind-running.md`.
