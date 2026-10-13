# The denominator was wrong

## What changed

Published chirality failure rates — and my own earlier tables — divide by every target in
the benchmark. But a ligand with no stereocentre cannot fail a chirality check, so those
targets dilute every rate.

Counting CIP-assigned stereocentres in each target's **input** ligand
(`<ID>_ligand_start_conf.sdf`, i.e. what the method was actually given to dock, never the
crystal structure):

    benchmark   targets   chiral        stereocentres
    selfdock       718     372 (51.8%)      1321
    xdock         1312     586 (44.7%)      1569
    astex           85      47 (55.3%)       109

Roughly half of PoseX carries no stereochemistry at all.

## Rates over the chiral subset (self-docking, raw output)

    method        fail/all   fail/CHIRAL   fail/achiral
    tankbind        37.6%       71.5%          1.2%
    fabind          34.7%       66.1%          0.9%
    deepdock        23.0%       44.4%          0.0%
    boltz           22.2%       40.6%          2.3%
    unimol          18.5%       34.4%          1.4%
    protenix        17.4%       32.6%          1.8%
    alphafold3      15.6%       28.8%          1.4%
    chai            14.2%       26.3%          1.2%
    rfaa             9.1%       16.9%          0.9%
    neuralplexer     7.3%       13.3%          0.9%
    boltz1x          1.7%        1.4%          2.0%
    glide            0.3%        0.6%          0.0%
    DS               0.3%        0.5%          0.0%
    ifd              0.1%        0.3%          0.0%

Cross-docking shows the same ordering: tankbind 62.3%, fabind 54.3%, deepdock 51.5%,
unimol 39.8%, protenix 36.6%, boltz 34.0%, alphafold3 26.1%, chai 24.9%.

## The achiral column is a control, not padding

A target with no stereocentre should essentially never fail the tetrahedral chirality
check. Across all 24 methods it sits at 0.0-2.3%. Nothing was tuned to produce that; it
falls out of the data and confirms the metric measures what it claims. A method with a
high achiral rate would mean the check was firing on something other than stereochemistry,
and none does.

## Why this matters for the claim

The repair tool is a guaranteed no-op on 346 of 718 self-docking targets. Reporting
improvement over all 718 would understate it by roughly half and would invite the obvious
objection that the tool does nothing most of the time — which is true, and which is fine,
because it does nothing *where there is nothing to do*.

The honest framing: the tool addresses a failure mode affecting **34.4% of the
stereochemically relevant targets** for Uni-Mol, and both denominators get reported.

Script: `scripts/chiral_normalised.py`. Counts: `data/stereocentre_counts.csv`.
