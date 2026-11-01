# Blind classification of docking methods by output parameterisation

**Purpose.** The PoseMend paper claims that a docking method's *output parameterisation*
determines whether it can produce the wrong enantiomer. We classified all 24 methods
ourselves — but we did it **after** seeing their chirality failure rates. That makes the
classification post-hoc, and it is listed as a limitation in the paper.

This exercise removes that limitation. A classifier who has never seen the failure rates
classifies the methods from their architectures alone. If their classification matches
ours, the limitation is answered with evidence.

---

## Who should do this

Someone who can read a methods section, and who has **not** seen the paper's results.
Good candidates: a classmate, a teacher, a lab contact, a student in another group.

**Do not do this yourself.** You already know the rates, so your classification cannot be
blind, and running it on yourself would be worse than not running it — it would look like
a control while being none.

---

## What the classifier must NOT see

- The paper, its figures, or any table of chirality failure rates
- `data/posex_published_selfdock_all24.csv` or `data/posex_published_crossdock_chirality.csv`
- `ANSWER_KEY.csv` in this folder
- Any conversation about which methods "break chirality"

They may read anything published about the methods themselves.

---

## The rule they apply

> **For each method, decide what its final output stage emits.**
>
> **C (Cartesian)** — the method produces per-atom 3D coordinates: predicted directly,
> denoised from noise, or reconstructed from a predicted interatomic distance matrix.
>
> **T (Torsional / rigid-body)** — the method produces a rigid-body placement
> (rotation + translation) and/or torsion angles about rotatable bonds, which are then
> applied to a conformer built beforehand from the molecular graph.
>
> **UNSURE** — the publication does not make the output stage clear.

One clarifying note they may be given, because it is the single most common mistake:
a method that predicts a **distance matrix** and then embeds it into coordinates counts as
**C**. A distance matrix is unchanged by reflection, so the handedness in the final
structure comes from the embedding step, not from the prediction.

Nothing else should be explained to them. In particular, do not tell them which answer
makes the paper's claim work.

---

## Steps

1. Give them `blind_classification_worksheet.csv` (24 methods, in randomised order,
   with references). It contains no results.
2. Ask them to fill in `YOUR_CLASSIFICATION__C_or_T_or_UNSURE` and
   `confidence__1to5` for every row, and to note anything ambiguous.
3. There is no time limit and no requirement to get them all. **UNSURE is a valid and
   useful answer** — tell them so explicitly, because a classifier who feels pressured to
   guess produces a weaker test than one who flags genuine ambiguity.
4. Save the completed file as `blind_classification_completed.csv` in this folder.
5. Run: `python score_blind_classification.py`

---

## What the scoring reports

- **Agreement** with our classification, and **Cohen's κ** (chance-corrected).
- **Every disagreement, named** — these matter more than the headline number.
- **The paper's statistics recomputed under *their* classification.** This is the real
  test: if the separation and the p-value survive being reclassified by someone who
  never saw the data, the finding does not depend on our labelling.

---

## How to report the outcome, whatever it is

Record the result in `notes/` and update the paper's limitations section, in all three
cases:

- **High agreement, result survives** → the post-hoc limitation is answered. Say so, give
  κ, and name any disagreements.
- **Disagreements that change the result** → the finding is weaker than claimed. Report
  the revised statistics as the primary ones. This is the outcome the exercise exists to
  be able to detect.
- **Many UNSURE** → the classification rule is less objective than the paper implies.
  That is itself a finding and belongs in the limitations.

Do not run this a second time with a different classifier because the first one
disagreed. If you want more than one classifier, decide that **before** seeing any
results, and report all of them.
