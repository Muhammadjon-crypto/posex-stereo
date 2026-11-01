# Blind classification: 24/24 agreement, kappa = 1.000

Date: 2026-11-01. Protocol: `blind_classification/BLIND_CLASSIFICATION_PROTOCOL.md`,
written and committed before the classification was performed.

## Who

An independent classifier with a chemistry background and computational chemistry
experience, who had not seen any result from this project. The classifier is the first
author's father; the relationship is disclosed here and must be disclosed in the paper.
Blinding is to the measurements, which held, but the relationship is reported rather than
left to be discovered.

## Result

| | |
|---|---|
| classified | 24 of 24 |
| UNSURE | 0 |
| agreement with our classification | **24 of 24 (100%)** |
| Cohen's kappa | **1.000** |
| disagreements | none |

The paper's statistics are unchanged under the independent labels, because the labels are
identical: Mann-Whitney p = 9.26e-05 (self-docking) and 7.63e-05 (cross-docking), with
DeepDock counted in the torsion/rigid group against the hypothesis.

## Three caveats, all of which belong in the write-up

### 1. Two of the 24 were decided by our instruction sheet, not by the classifier

`FOR_THE_CLASSIFIER.md` states explicitly that a method predicting an interatomic distance
matrix and embedding it counts as Cartesian. TankBind and Uni-Mol are exactly those two
methods, and the classifier's note on TankBind reads "counting explicitly as C" --
echoing the instruction rather than reaching an independent judgement.

Those two are also the #1 and #5 highest Cartesian failure rates on self-docking. Dropping
both:

| | all 24 | 22, rule-given removed |
|---|---|---|
| self-docking | p = 9.26e-05 | p = 2.53e-04 |
| cross-docking | p = 7.63e-05 | p = 2.02e-04 |

The finding does not depend on them. Reported as a caveat, not a flaw, and the sensitivity
is reported alongside.

We wrote that clarification into the instruction sheet because the distance-matrix case is
the one most often misunderstood, and leaving it out would have produced UNSURE answers
rather than independent ones. It was the right call for data quality and the wrong call
for independence on those two rows. Both facts are reported.

### 2. DeepDock was independently classified torsion/rigid

The classifier marked DeepDock **T** at confidence 4, agreeing with the determination we
reached only by reading its source. This is independent confirmation that the
counterexample is genuinely a counterexample, made by someone who did not know the
classification mattered. It strengthens the open problem rather than resolving it.

### 3. Open question on how the classification was produced

Zero UNSURE responses across 24 methods, confidence 4 or 5 on every row, and a uniform
register across all notes. This is consistent with an expert who knows the literature
well. It is also consistent with the use of an AI assistant or literature tool to draft
the answers.

This must be established before the paper describes the exercise, because "independent
classification by a computational chemist" and "classification by a computational chemist
using an AI assistant" are different claims and only one is true. Blinding to the
measurements holds in either case. Pending an answer, the paper states what is verified:
the classifier had not seen the results, and the classification was made against a
pre-committed protocol.

## Status of the limitation

The post-hoc classification limitation recorded in the paper is now answered, with the two
caveats above attached. The limitation text is updated rather than deleted.
