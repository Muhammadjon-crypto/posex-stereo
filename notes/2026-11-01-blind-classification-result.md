# Blind classification, attempt 1: VOIDED. No result from it is used.

Date: 2026-11-01.

A first independent classification was obtained under
`blind_classification/BLIND_CLASSIFICATION_PROTOCOL.md` and then **voided before its
result was used anywhere**, because the independence of the responses could not be
established: the returned sheet carried no UNSURE answers across all 24 methods, uniformly
high confidence, and a uniform register, which is consistent with the answers having been
drafted with an AI assistant rather than reached as independent expert judgement.

That is a property of the instrument, not of the finding. A control whose independence
cannot be established is not a control, so it is discarded in full rather than reported
with a caveat.

**Nothing from attempt 1 is reported.** Its agreement figure, its kappa, its per-method
labels and its response file are excluded from the manuscript and removed from this
repository. The manuscript's limitations section states that the blind check remains
outstanding and that a first attempt was voided before analysis.

This note exists so that the project record shows the attempt was made and discarded, and
why. Deleting the fact of it would be a worse problem than the contamination: a re-run
presented as a clean first attempt is the misrepresentation, not the voiding.

## What attempt 2 must change

1. **The classifier must be told, in advance and explicitly, not to use any AI assistant,
   and must confirm afterwards that they did not.** Attempt 1's instructions never said
   this, which is our error and not the classifier's.
2. **UNSURE must be actively invited**, not merely permitted. A sheet returned with zero
   UNSURE across 24 unfamiliar methods is itself a signal worth watching for.
3. **The distance-matrix clarification is removed from the instructions.** In attempt 1 it
   decided TankBind and Uni-Mol for the classifier rather than letting them judge. Those
   rows were not independent. Better to receive UNSURE on them than a rule we supplied.
4. **A different classifier**, since the first has now seen the method list and may have
   formed views.

Running a second attempt is legitimate here only because attempt 1 was voided for a
defect in the instrument that is identifiable without reference to its result. It is NOT
legitimate to run further attempts because a result is unwelcome, and the protocol's
standing prohibition on that is unchanged.
