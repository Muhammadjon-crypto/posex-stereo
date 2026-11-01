# Classifying docking methods by what their output stage produces

Thank you for doing this. It should take under two hours, and partial answers are useful.

## The task in one sentence

For each of 24 protein–ligand docking methods, decide **what the method's final output
stage actually produces**: 3D coordinates for each atom, or a placement plus torsion
angles applied to a conformer that was built beforehand.

That is the whole question. It is not about accuracy, speed, or whether the method is
physics-based or machine-learned.

## The three answers

Write one of these in the `YOUR_CLASSIFICATION__C_or_T_or_UNSURE` column.

**C — Cartesian output.** The method's output is per-atom positions. This includes:
- a network that regresses $(x, y, z)$ for every atom
- a diffusion or flow model that denoises atom positions in Cartesian space
- co-folding methods that emit a structure the way a structure-prediction model does
- **a method that predicts an interatomic distance matrix and then embeds it into 3D**

**T — torsional / rigid-body output.** The method's output is a transformation applied to
a conformer generated beforehand from the molecular graph (typically by a conformer
generator such as ETKDG, or by the method's own ligand-preparation step). The search
variables are some combination of:
- translation (3 degrees of freedom)
- rigid-body rotation (3 degrees of freedom)
- torsion angles about rotatable bonds

Classical docking programs are usually of this kind, but please judge each method on what
its own publication says rather than on what family it belongs to.

**UNSURE.** The publication does not make the output stage clear, or the method does
something that does not fit either description. **This is a perfectly good answer** and we
would rather have it than a guess. Please use the notes column to say what was unclear.

## One point that is easy to miss

A method that predicts **interatomic distances** and reconstructs coordinates from them
counts as **C**, not T. A distance matrix is unchanged by reflection, so whatever
handedness appears in the final structure is produced by the embedding step rather than
predicted by the model.

## What to fill in

The file `blind_classification_worksheet.csv` has 24 rows. For each:

| column | what to put |
|---|---|
| `YOUR_CLASSIFICATION__C_or_T_or_UNSURE` | `C`, `T`, or `UNSURE` |
| `confidence__1to5` | 1 = guessing, 5 = certain from reading the paper |
| `notes` | anything ambiguous, or what you based the call on |

The `family_hint` column is a rough descriptor we added only to help you find the right
paper. Please do not treat it as the answer — in at least some cases it will not match
what the method actually emits.

Save your filled-in version in the same folder as
**`blind_classification_completed.csv`**.

## Please do not

- Look at any results, tables or figures from the project this feeds into
- Ask which classification would be convenient

Both would defeat the purpose. The value of this exercise comes entirely from the
classification being made without knowledge of the outcome it will be compared against.

## Why it is being done this way

The project behind this made the same classification itself, but did so *after* seeing
the measurements it would be compared with. That ordering makes the classification
post-hoc and is recorded as a weakness in the write-up. An independent classification made
without sight of the measurements is the standard remedy. Whatever you conclude will be
reported, including if it disagrees with ours.
