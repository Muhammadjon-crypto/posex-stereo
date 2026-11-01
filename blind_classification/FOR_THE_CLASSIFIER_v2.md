# Classifying docking methods by what their output stage produces

Thank you for doing this. Please read this page before starting — it is short, and two of
the requests in it are unusual.

## Please do not use ChatGPT, Claude, or any other AI assistant for this

Not for the classifications, not for the notes, not for summarising the papers. The entire
value of this exercise depends on the answers being your own reading of the primary
sources. An AI-assisted sheet is worse than no sheet at all, because it looks like an
independent check while not being one, and it would have to be discarded.

**When you return the sheet, please include one line confirming you did not use one.**

If you would rather not do it under that constraint, that is completely fine — please just
say so, and nothing is lost.

## The task in one sentence

For each of 24 protein–ligand docking methods, decide **what the method's final output
stage actually produces**: 3D coordinates for each atom, or a transformation applied to a
conformer that was generated beforehand.

It is not about accuracy, speed, or whether the method is physics-based or learned.

## The three answers

**C** — the method's output is **per-atom 3D coordinates**. The network or algorithm
produces positions.

**T** — the method's output is a **transformation applied to a conformer generated
beforehand** from the molecular graph. The search or prediction variables are some
combination of translation, rigid-body rotation, and torsion angles about rotatable bonds.

**UNSURE** — the publication does not make the output stage clear, or the method does
something that fits neither description cleanly.

**UNSURE is a genuinely useful answer and I would rather have it than a guess.** Some of
these are commercial programs that do not document their search variables properly, and
some are preprints that are vague about the final decoder. If you cannot establish it from
the source, please say so rather than inferring from what the method resembles. A sheet
with several UNSUREs is a better result than a sheet with none.

I have deliberately not given you any rule for borderline cases, because I do not want to
hand you the answer on the ones that are actually interesting. Use your own judgement and
record the reasoning.

## Two things I am asking for beyond the classification

**1. Where you found it.** For each method, note the specific place in the source that
told you — a section number, figure, equation, or algorithm box ("Alg. 1", "§3.2",
"Fig. 2b", "the loss in Eq. 4"). If it came from the code rather than the paper, say that
instead. If you could not find it anywhere specific, leave it blank and mark the row
UNSURE.

**2. The three hardest calls.** At the end, please tell me which three you found most
difficult and why. This is as useful to me as the classifications themselves.

## What to fill in

| column | what to put |
|---|---|
| `YOUR_CLASSIFICATION__C_or_T_or_UNSURE` | `C`, `T`, or `UNSURE` |
| `confidence__1to5` | 1 = guessing, 5 = certain from the source |
| `WHERE_YOU_FOUND_IT__section_figure_or_equation` | the specific locator, or blank |
| `notes` | your reasoning, as brief as you like |

Save it as **`blind_classification_completed.csv`**.

There is no deadline and no requirement to finish all 24. A partial sheet with locators is
worth more than a complete one without them.

## Please also avoid

Looking at any results, figures, or tables from the project this feeds into, and asking me
which classification would be convenient. I will not tell you, because knowing would
invalidate the exercise.

## Why it is done this way

The project behind this made the same classification itself, but did so after seeing the
measurements it would be compared against. That ordering makes our classification
post-hoc, and it is recorded as a weakness in the write-up. An independent classification
made without sight of those measurements is the standard remedy. Whatever you conclude
will be reported as it stands, including where it disagrees with us.
