# TankBind: working, and the three things that nearly broke it silently

Date: 2026-10-14. Supersedes the environment section of
`2026-10-14-tankbind-environment.md`, which described the Python 3.10 attempt.

TankBind now runs end-to-end on CPU in the container. Verified on a 5-target test: five
poses written, roughly 60 s including dataset construction. Full 718-target run launched.

## Final environment

Python **3.8** (via `uv`), torch 2.0.1, torchdrug **0.1.2**, **rdkit-pypi 2022.9.5**,
torch_scatter and torch_cluster compiled from source (`MAX_JOBS=1`, `FORCE_ONLY_CPU=1`),
torch_geometric 2.5.3 (so torch_sparse is never required), numpy < 2, p2rank 2.3 under
**JDK 17**. Exact versions in `data/tankbind_requirements.txt`.

## 1. The bond-feature width is set by the RDKit version

The first run died with `mat1 and mat2 shapes cannot be multiplied (12x20 and 19x56)`:
the checkpoint wants 19-dim bond features, torchdrug 0.2.1 produced 20.

The obvious move — slice a column — would have been guesswork, so the two versions were
diffed instead:

    torchdrug 0.1.2:  onehot(type) + onehot(dir) + onehot(stereo) + [conjugated] + bond_length
    torchdrug 0.2.1:  onehot(type) + onehot(dir) + onehot(stereo) + [conjugated]

0.1.2 has *more* terms, not fewer, so the version alone does not explain it. The one-hot
widths are `range(len(Chem.rdchem.BondDir.values))` and
`range(len(Chem.rdchem.BondStereo.values))` — **sized from RDKit's enums at import time.**

    checkpoint:  4 + nd + ns + 1 + 1  = 19   =>  nd + ns = 13
    RDKit 2022.09:  BondDir 7 + BondStereo 6 = 13   ✓   dim = 19
    RDKit 2026.09:  BondDir 7 + BondStereo 8 = 15   ✗   dim = 21 (or 20 without bond_length)

RDKit added two `BondStereo` values (atropisomers) after 2022. **A pure dependency
upgrade silently changes a trained model's input dimension.** Here it failed loudly
because the matrix shapes disagreed. Had the widths happened to match, it would have
fed the network permuted features and produced plausible, wrong poses.

Worth stating plainly because it rhymes with this project's whole subject: information
destroyed or reshaped between tools, with no error raised.

## 2. A shim that is allowed, and one that was not

torchdrug 0.1.2 predates torch 2.0 and calls `torch._six.string_classes`, removed in 2.0.
It appears exactly once, in `torchdrug/patch.py`, checking whether a **buffer name** is a
string. `scripts/run_tankbind_wrapped.py` restores torch 1.12's definition,
`(str, bytes)`, and nothing else, then runs PoseX's own driver unmodified.

The distinction matters and is the reason both were not treated the same way:

* The `_six` shim affects a type check on a string identifier. It cannot change a tensor,
  a weight or a number. The model either registers its buffers or raises.
* The bond-feature mismatch was **not** patched around, because narrowing a feature vector
  by guesswork changes what the network actually sees, with no error to catch it.

Downgrading to torch 1.12, as TankBind's README says, would avoid the shim but requires
recompiling torch_scatter and torch_cluster for a change that provably cannot move a
number. Rejected on that basis, and recorded here so the choice is reviewable.

## 3. p2rank needed an older JVM

p2rank 2.3 fails on Java 21 (`Unsupported class file major version 65` — its Groovy),
and its launcher script breaks on the `JAVA_TOOL_OPTIONS` this environment exports.
`scripts/prank_wrap.sh` pins Temurin JDK 17 and clears that variable. Throughput: 5
proteins in 11 s, so ~27 min for 718.

## A process note

An earlier build was watched for roughly 40 minutes with `pgrep -fc cc1plus`, which
**matches the pgrep process itself** and therefore always returns 1. The compile had
already died. `ps -eo comm | grep -c '^cc1plus$'` plus load average is the honest check.
Rebuilt, torch_scatter took about four minutes — the hour was never real work.

## Stereochemistry reference for TankBind

Unlike Uni-Mol, TankBind does not place the provided conformer: it generates its own with
RDKit from the ligand SMILES (`_predict_ligand_feature` →
`generate_sdf_from_smiles_using_rdkit`) and writes its pose from that molecule. So the
correct reference for detecting inverted centres in a TankBind pose is
`output/rdkit/<ID>_ligand.sdf`, **not** `<ID>_ligand_start_conf.sdf`. The runner saves it.
This must be wired into the detector before any TankBind repair numbers are produced.
