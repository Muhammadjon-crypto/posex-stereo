# When is an InChI comparison a valid stand-in for PoseBusters?

Date: 2026-10-14. Methods note. It decides how several verifications in this project
should be read, including one that was briefly doubted and one that was briefly believed.

## Why it came up

With the TankBind run partway through (180 of 718 poses), an early reproduction-gate
reading was taken using InChI `/t` layers rather than PoseBusters, because PoseBusters is
a ~35-minute pass and the poses were not complete. It said our TankBind chirality failure
was **45.98%** against the published **71.51%** — 25.5 pp *better* than the authors.

A result that flatters the pipeline is the first one to distrust, so the proxy was
calibrated against cases where the PoseBusters answer is already known.

## Calibration

Comparing each pose's InChI layers against its docking input, over all 718 Uni-Mol poses:

| pose set | readable | InChI `/t` mismatch | PoseBusters `tetrahedral_chirality` FAIL |
|---|---|---|---|
| raw | 585 / 718 | 13.85% | **20.89%** |
| repaired (v1) | 585 / 718 | **0.68%** | **0.70%** |

**On readable poses the proxy is essentially exact** — 0.68 against 0.70. The entire gap
on the raw set comes from the **133 poses that RDKit cannot sanitise**, which the InChI
check silently skips and PoseBusters still scores. Those are disproportionately the
broken poses, so skipping them flatters the number.

## What this licenses, and what it does not

**Valid.** The E/Z verification in `2026-10-13-ez-doublebonds.md` — 134/134 clean by
InChI on the targets v2 acts on. Every one of those poses was readable, and on readable
poses the proxy matches PoseBusters to 0.02 pp. That verification stands. It was briefly
doubted here and the doubt was wrong.

**Not valid.** Any rate computed over a pose set containing unreadable members, which is
most raw model output. The proxy does not fail gracefully there: it reports a *better*
number rather than an error.

## The TankBind early reading, resolved as far as it can be

The first explanation offered — that the proxy understates failure, so TankBind is
probably near 71.51% after all — was **wrong**, and is recorded here rather than quietly
dropped. All 180 TankBind poses were readable, because TankBind writes its pose from an
RDKit molecule and its output always sanitises. So dropped poses cannot explain the gap.

That leaves two live possibilities, not distinguishable yet:

1. **Sample bias.** The 180 are the first rows of the benchmark CSV, not a random draw:
   87 chiral targets against the published 372.
2. **A real difference** between our TankBind run and the authors'.

Resolved only by PoseBusters on the complete set. No conclusion is drawn before then.

## The general lesson, which has now cost twice

Both times a stand-in was validated instead of the thing that actually judges, the
stand-in agreed with what was hoped for:

* `topofix` v1 checked `CalcMolFormula` on the **in-memory molecule**, wrote the file with
  a writer that undid the fix, and gained exactly zero when scored.
* The gate above checked an **InChI layer** instead of PoseBusters and reported a 25 pp
  improvement that may be an artefact of which poses the proxy can read.

A proxy is acceptable for a fast signal when its agreement with the real measure has been
established **on the same kind of data**. It is not acceptable as the basis of a claim.
Every headline number in this project comes from PoseX's own scoring chain.
