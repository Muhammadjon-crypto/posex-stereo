# Pre-registration: cross-docking, and why TankBind uses a subset

Date: 2026-10-16. **Written and committed before any cross-docking pose has been scored.**
The TankBind subset below was drawn before its first chunk completed; 0 of 1312 poses
existed at the time of writing.

## Why a subset for TankBind, and not for Uni-Mol

Uni-Mol cross-docking runs on Kaggle, which completes unattended: **all 1312 targets**,
no subsetting.

TankBind cross-docking runs in this project's cloud container, which is reclaimed
whenever the conversation is idle. The run has been started four times and reached
0 of 1312 poses each time, because it needs roughly three hours of continuous runtime and
only progresses while work is actively happening. This is an infrastructure limit, not a
scientific choice, and the honest response is to fix the scope in advance rather than
report whatever happened to finish.

## The subset

    n = 300 of 1312
    pandas .sample(n=300, random_state=42) over the 1312-row TankBind input table
    sorted by PDB_CCD_ID
    sha256 of the sorted ID list:
      2fc34e218884e72d3a66fa9515f0ce86e365ffb8ec2a104f99180a7bcc7e7511

The full list is in `data/tankbind_xdock_subset300.txt`. The checksum is recorded so the
selection can be shown to predate the results.

Published TankBind cross-docking has 28.51% chirality failure over all targets, so a
random 300 should contain roughly 150 chiral targets and roughly 85 with inverted
centres — ample power for the primary endpoint, which is a drop from ~28% to near zero.
The secondary endpoint, PoseX success, is expected to be small and imprecise at this n,
and is reported with that caveat rather than leaned on.

## What cross-docking tests that self-docking does not

In self-docking the receptor is the structure the ligand was crystallised in, so the
pocket already fits it. In cross-docking it is not, and the pocket does not. Every result
so far — both methods, both gates, both ablations — is self-docking only.

## Expectations, recorded in advance

From the published tables, chirality failure is **lower** in cross-docking than
self-docking for both methods:

| | self-dock | cross-dock |
|---|---|---|
| Uni-Mol | 20.89% | **18.37%** |
| TankBind | 37.05% | **28.51%** |

This is the opposite of what the overall difficulty would suggest (Uni-Mol's RMSD ≤ 2 Å
drops from 75.35% to 66.84%). So the prediction is that **PoseMend's headroom is smaller
on cross-docking than on self-docking**, despite the benchmark being harder. If the gain
comes in materially above that, the reason needs establishing before it is reported as a
success.

## Criteria

Same as the self-docking pre-registrations, operator frozen at its Uni-Mol settings:

* **Primary.** Chirality failure on chiral targets falls to ≤ 5% after repair.
* **Harm.** ≤ 2% of previously-passing targets broken.
* **Fidelity.** Median heavy-atom shift ≤ 0.5 Å (expected to fail for TankBind, as it did
  on self-docking, driven by the receptor clash term).
* **Secondary.** PoseX success change, reported whatever it is.
* **Kill criterion.** Chirality failure above 20% after repair means the mechanism does
  not hold on cross-docking, reported as a negative result.

## Reproduction gate first

As with self-docking, neither method's repair numbers are believed until the raw run
reproduces the published table: Uni-Mol 66.84% RMSD ≤ 2 Å / 18.37% chirality failure,
TankBind 24.70% / 28.51%. For the TankBind subset the comparison is against the published
values restricted to the same 300 IDs, not against the full-set published figure.
