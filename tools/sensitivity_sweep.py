#!/usr/bin/env python3
"""Sensitivity sweep for the BLAST false-positive classifier.

Re-scores the saved per-sample BLAST TSVs (NO re-BLAST) under a grid of decisions and
reports how the classification counts move. Single-threaded (run with -c 1).

Three analyses:
  threshold : percent_match TRUE cutoff swept 50/60/70/80/90   (pid gate off)
  pidgate   : mean %id-of-matching-reads gate none/80/85/90/95 (percent_match >= 80)
  toggle    : baseline vs no-tie-aware vs no-uncultured-gate vs uncultured_uninformative
              (all at percent_match >= 80, pid gate off)

Writes a tidy TSV (analysis, setting, classification, n) and prints one table per analysis.

  python tools/sensitivity_sweep.py --blast_dir DIR --taxid_list TSV --taxid_names CSV --output OUT.tsv
"""
import os, argparse, importlib.util
from collections import Counter
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "fp", os.path.join(_HERE, "..", "workflow", "scripts", "false_positive_detection.py"))
fp = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(fp)

THR = [50, 60, 70, 80, 90]
PID = [None, 80, 85, 90, 95]
MODES = ["tie+gate (baseline)", "no tie-aware", "no uncultured gate", "uncultured_uninformative"]
CLASSES = ["TRUE_POSITIVE", "UNCERTAIN", "FALSE_POSITIVE", "UNCULTURED_DOMINANT", "NO_DATA"]


def matching_pidents(df, expected):
    """tie-aware: one %id per read that counts = target hit's %id at the read's best bitscore."""
    if df is None or df.empty:
        return pd.Series(dtype=float)
    mb = df.groupby("qseqid")["bitscore"].transform("max")
    top = df[df["bitscore"] >= mb - 1e-6].copy()
    top["_m"] = top["hit_organism"].map(lambda o: fp.organism_matches(o, expected))
    tmatch = top[top["_m"]]
    if tmatch.empty:
        return pd.Series(dtype=float)
    return tmatch.groupby("qseqid")["pident"].max()


def mean_matching_pid(r1, r2, exp):
    pid = pd.concat([matching_pidents(r1, exp), matching_pidents(r2, exp)])
    return float(pid.mean()) if len(pid) else None


def label(s1, s2, threshold=80.0, min_match_reads=3, uncultured_gate=True,
          pid_gate=None, mean_pid=None):
    """Parameterized mirror of fp.classify(). pid_gate failing a would-be TRUE -> UNCERTAIN."""
    valid = [s for s in (s1, s2) if s and s.get("status") == "complete" and s.get("n_reads", 0) > 0]
    if not valid:
        return "NO_DATA"
    avg_pct = sum(s["pct_match"] for s in valid) / len(valid)
    avg_unc = sum(s.get("pct_uncultured", 0) for s in valid) / len(valid)
    ranks = [s.get("expected_rank") for s in valid]
    n_matches = [s.get("n_match", 0) for s in valid]
    total_reads = sum(s.get("n_reads", 0) for s in valid)
    if uncultured_gate and avg_unc > 50.0:
        return "UNCULTURED_DOMINANT"
    if avg_pct >= threshold:
        ok = (all(r is not None and r <= 2 for r in ranks)
              and all(n >= min_match_reads for n in n_matches)
              and total_reads >= 2
              and (pid_gate is None or (mean_pid is not None and mean_pid >= pid_gate)))
        return "TRUE_POSITIVE" if ok else "UNCERTAIN"
    if avg_pct < 10.0:
        return "FALSE_POSITIVE"
    return "UNCERTAIN"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast_dir", required=True)
    ap.add_argument("--taxid_list", required=True)
    ap.add_argument("--taxid_names", required=True)
    ap.add_argument("--output", required=True)
    a = ap.parse_args()

    names = pd.read_csv(a.taxid_names)
    t2n = dict(zip(names["taxid"].astype(str), names["organism_name"]))
    pairs = pd.read_csv(a.taxid_list, sep="\t", header=None, names=["sample", "taxid"], dtype=str).dropna()

    counts = Counter()
    for i, (sample, grp) in enumerate(pairs.groupby("sample", sort=True), 1):
        df = fp.load_sample(os.path.join(a.blast_dir, f"{sample}_blast_results.tsv"))
        for taxid in grp["taxid"].astype(str):
            exp = t2n.get(taxid, f"taxid_{taxid}")
            if df is None:
                for t in THR: counts[("threshold", f"pm>={t}", "NO_DATA")] += 1
                for g in PID: counts[("pidgate", "none" if g is None else f">={g}", "NO_DATA")] += 1
                for m in MODES: counts[("toggle", m, "NO_DATA")] += 1
                continue
            sub = df[df["taxid"] == taxid]
            r1, r2 = sub[sub["read"] == "R1"], sub[sub["read"] == "R2"]
            t1 = fp.analyze_reads(r1, exp, tie_aware=True)
            t2 = fp.analyze_reads(r2, exp, tie_aware=True)
            mpid = mean_matching_pid(r1, r2, exp)
            for t in THR:
                counts[("threshold", f"pm>={t}", label(t1, t2, threshold=t))] += 1
            for g in PID:
                counts[("pidgate", "none" if g is None else f">={g}",
                        label(t1, t2, threshold=80, pid_gate=g, mean_pid=mpid))] += 1
            counts[("toggle", "tie+gate (baseline)", label(t1, t2))] += 1
            n1 = fp.analyze_reads(r1, exp, tie_aware=False)
            n2 = fp.analyze_reads(r2, exp, tie_aware=False)
            counts[("toggle", "no tie-aware", label(n1, n2))] += 1
            counts[("toggle", "no uncultured gate", label(t1, t2, uncultured_gate=False))] += 1
            u1 = fp.analyze_reads(r1, exp, tie_aware=True, uncultured_uninformative=True)
            u2 = fp.analyze_reads(r2, exp, tie_aware=True, uncultured_uninformative=True)
            counts[("toggle", "uncultured_uninformative", label(u1, u2))] += 1
        if i % 25 == 0:
            print(f"  ...{i} samples", flush=True)

    rows = [{"analysis": an, "setting": st, "classification": cl, "n": n}
            for (an, st, cl), n in sorted(counts.items())]
    out = pd.DataFrame(rows)
    out.to_csv(a.output, sep="\t", index=False)

    def show(analysis, order):
        print(f"\n=== {analysis} ===")
        piv = out[out["analysis"] == analysis].pivot_table(
            index="setting", columns="classification", values="n", fill_value=0)
        for c in CLASSES:
            if c not in piv.columns:
                piv[c] = 0
        print(piv[CLASSES].reindex(order).to_string())

    show("threshold", [f"pm>={t}" for t in THR])
    show("pidgate", ["none"] + [f">={g}" for g in PID if g is not None])
    show("toggle", MODES)
    print(f"\nwrote {a.output}")


if __name__ == "__main__":
    main()
