#!/usr/bin/env python3
"""
Chirality failure rates with the correct denominator.

Published per-method rates divide by every target in the benchmark. But roughly half of
PoseX has no stereocentre at all, so those targets cannot contribute a chirality failure
and should not dilute the rate. This recomputes failures over the chiral subset only:
the targets whose INPUT ligand (<ID>_ligand_start_conf.sdf, i.e. what the method was
given to dock) carries at least one CIP-assigned stereocentre.
"""
import os, glob
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
cnt = pd.read_csv(os.path.join(ROOT, "data", "stereocentre_counts.csv"))

rows = []
for path in sorted(glob.glob(os.path.join(ROOT, "data", "posex_results", "*.csv"))):
    base = os.path.basename(path)[:-4]
    for pfx in ("selfdock_raw","selfdock_relax","xdock_raw","xdock_relax","astex_raw","astex_relax"):
        if base.startswith(pfx + "_"):
            bench, cond = pfx.rsplit("_", 1); method = base[len(pfx)+1:]
            break
    else:
        continue
    df = pd.read_csv(path, low_memory=False)
    if "PDB_CCD_ID" not in df.columns or "tetrahedral_chirality" not in df.columns:
        continue
    sub = cnt[cnt.benchmark == bench][["PDB_CCD_ID","n_stereocentres"]]
    m = df[["PDB_CCD_ID","tetrahedral_chirality"]].merge(sub, on="PDB_CCD_ID", how="inner")
    m["fail"] = ~m.tetrahedral_chirality.astype(str).str.strip().eq("True")
    chiral = m[m.n_stereocentres > 0]
    achiral = m[m.n_stereocentres == 0]
    rows.append(dict(
        benchmark=bench, condition=cond, method=method,
        n_total=len(m), n_chiral=len(chiral),
        fail_all=100*m.fail.mean(),
        fail_chiral=100*chiral.fail.mean() if len(chiral) else float("nan"),
        fail_achiral=100*achiral.fail.mean() if len(achiral) else float("nan"),
        n_fail=int(m.fail.sum()),
    ))

out = pd.DataFrame(rows).sort_values(["benchmark","condition","fail_chiral"], ascending=[True,True,False])
out.to_csv(os.path.join(ROOT, "results", "chirality_normalised.tsv"), sep="\t", index=False, float_format="%.2f")

for bench in ["selfdock","xdock"]:
    for cond in ["raw"]:
        s = out[(out.benchmark==bench)&(out.condition==cond)]
        if s.empty: continue
        print(f"\n=== {bench} / {cond}  ({s.n_total.iloc[0]} targets, {s.n_chiral.iloc[0]} chiral) ===")
        print(f"{'method':16s} {'fail/all':>9s} {'fail/chiral':>12s} {'fail/achiral':>13s}")
        for _, r in s.head(14).iterrows():
            print(f"{r.method:16s} {r.fail_all:8.1f}% {r.fail_chiral:11.1f}% {r.fail_achiral:12.1f}%")
print("\nwrote results/chirality_normalised.tsv")
