"""Score a blind classification against ours, and re-test the paper's claim under it.

Usage:  python score_blind_classification.py [completed.csv]

Reads the classifier's completed worksheet, compares it with ANSWER_KEY.csv, and — the
part that matters — recomputes the separation statistics using THEIR labels instead of
ours. If the result only holds under our labelling, this prints that plainly.
"""
import sys, os, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
COMPLETED = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "blind_classification_completed.csv")
KEY = os.path.join(HERE, "ANSWER_KEY.csv")


def load_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def main():
    if not os.path.exists(COMPLETED):
        sys.exit(f"Not found: {COMPLETED}\nSave the filled-in worksheet there first.")

    key = {r["method"]: (r["class"], float(r["selfdock_chirality_fail"]),
                         float(r["crossdock_chirality_fail"])) for r in load_csv(KEY)}
    got = load_csv(COMPLETED)

    theirs, missing = {}, []
    for r in got:
        m = r["method"].strip()
        v = (r.get("YOUR_CLASSIFICATION__C_or_T_or_UNSURE") or "").strip().upper()
        if v in ("C", "T", "UNSURE"):
            theirs[m] = v
        else:
            missing.append(m)

    if missing:
        print(f"!! {len(missing)} rows not classified: {', '.join(missing)}")
        print("   Scoring the rest.\n")

    both = [m for m in theirs if m in key]
    unsure = [m for m in both if theirs[m] == "UNSURE"]
    decided = [m for m in both if theirs[m] != "UNSURE"]

    agree = [m for m in decided if theirs[m] == key[m][0]]
    disagree = [m for m in decided if theirs[m] != key[m][0]]

    print("=" * 66)
    print("BLIND CLASSIFICATION — AGREEMENT")
    print("=" * 66)
    print(f"  classified      : {len(both)} of {len(key)}")
    print(f"  decided (C/T)   : {len(decided)}")
    print(f"  UNSURE          : {len(unsure)}" + (f"  -> {', '.join(unsure)}" if unsure else ""))
    print(f"  agree with ours : {len(agree)} of {len(decided)} "
          f"({100*len(agree)/max(len(decided),1):.1f}%)")

    # Cohen's kappa over the decided subset
    if decided:
        a = np.array([theirs[m] == "C" for m in decided])
        b = np.array([key[m][0] == "C" for m in decided])
        po = (a == b).mean()
        pe = a.mean()*b.mean() + (1-a.mean())*(1-b.mean())
        kappa = (po - pe) / (1 - pe) if pe < 1 else float("nan")
        print(f"  Cohen's kappa   : {kappa:.3f}")

    if disagree:
        print("\n  DISAGREEMENTS (these matter more than the headline number):")
        for m in disagree:
            print(f"    {m:<24} ours={key[m][0]}   theirs={theirs[m]}")
    else:
        print("\n  No disagreements.")

    # --- the real test: does the paper's result survive THEIR labels? ---
    try:
        from scipy import stats
    except ImportError:
        print("\n(scipy not available — skipping the re-test)")
        return

    print("\n" + "=" * 66)
    print("THE PAPER'S CLAIM, RECOMPUTED UNDER THEIR CLASSIFICATION")
    print("=" * 66)
    for col, idx in (("self-docking", 1), ("cross-docking", 2)):
        C = [key[m][idx] for m in decided if theirs[m] == "C"]
        T = [key[m][idx] for m in decided if theirs[m] == "T"]
        if len(C) < 2 or len(T) < 2:
            print(f"  {col}: too few in one group to test")
            continue
        u, p = stats.mannwhitneyu(C, T, alternative="greater")
        gap = min(C) - max(T)
        print(f"  {col}:")
        print(f"     Cartesian n={len(C):2d}  range {min(C):5.2f}-{max(C):5.2f}%")
        print(f"     Torsional n={len(T):2d}  range {min(T):5.2f}-{max(T):5.2f}%")
        print(f"     separation gap {gap:+.2f} pp "
              f"({'complete, no overlap' if gap > 0 else 'OVERLAP'})")
        print(f"     Mann-Whitney p = {p:.3g}")

    print("\n" + "-" * 66)
    print("Report whatever this says. If the separation or the p-value is materially")
    print("worse under their labels, that is the honest primary result and the paper's")
    print("numbers should be revised to match.")


if __name__ == "__main__":
    main()
