#!/usr/bin/env python3
"""Backtest a 'mean %id of matching reads' gate on the CURRENT tie-aware rule.

For every (sample, taxid) it scores the detection exactly as the pipeline does in tie-aware mode
(percent_match >= threshold, target in top-2, > 2 matching reads, >= 2 reads) AND computes the mean
BLAST %identity across the reads that COUNT toward the target (tie-aware). Then it reports, among the
detections currently called TRUE_POSITIVE, how many a 'mean matching %id >= T' gate would drop, for
T = 80/85/90/95, and which organisms. Free: re-scores the saved per-sample TSVs, no re-BLAST.
Single-threaded (run with -c 1).

    python tools/pident_gate_backtest.py --blast_dir DIR --taxid_list TSV --taxid_names CSV --output OUT.tsv
"""
import os, argparse, importlib.util
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location(
    "fp", os.path.join(_HERE, "..", "workflow", "scripts", "false_positive_detection.py"))
fp = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(fp)


def matching_pidents(df, expected):
    """One %id per read that COUNTS (tie-aware): the target hit's %id at the read's best bitscore."""
    if df is None or df.empty:
        return pd.Series(dtype=float)
    mb = df.groupby("qseqid")["bitscore"].transform("max")
    top = df[df["bitscore"] >= mb - 1e-6].copy()
    top["_m"] = top["hit_organism"].map(lambda o: fp.organism_matches(o, expected))
    tmatch = top[top["_m"]]
    if tmatch.empty:
        return pd.Series(dtype=float)
    return tmatch.groupby("qseqid")["pident"].max()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--blast_dir", required=True)
    ap.add_argument("--taxid_list", required=True)
    ap.add_argument("--taxid_names", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--threshold", type=float, default=80.0)
    ap.add_argument("--min_match_reads", type=int, default=3)
    a = ap.parse_args()

    names = pd.read_csv(a.taxid_names)
    t2n = dict(zip(names["taxid"].astype(str), names["organism_name"]))
    pairs = pd.read_csv(a.taxid_list, sep="\t", header=None, names=["sample", "taxid"], dtype=str).dropna()

    rows = []
    for i, (sample, grp) in enumerate(pairs.groupby("sample", sort=True), 1):
        df = fp.load_sample(os.path.join(a.blast_dir, f"{sample}_blast_results.tsv"))
        for taxid in grp["taxid"].astype(str):
            exp = t2n.get(taxid, f"taxid_{taxid}")
            rec = {"sample": sample, "taxid": taxid, "expected_organism": exp}
            if df is None:
                rec.update(classification="NO_DATA", n_match=0, mean_matching_pident=None)
            else:
                sub = df[df["taxid"] == taxid]
                r1, r2 = sub[sub["read"] == "R1"], sub[sub["read"] == "R2"]
                label = fp.classify(fp.analyze_reads(r1, exp, tie_aware=True),
                                    fp.analyze_reads(r2, exp, tie_aware=True),
                                    a.threshold, a.min_match_reads)[0]
                pid = pd.concat([matching_pidents(r1, exp), matching_pidents(r2, exp)])
                rec.update(classification=label, n_match=int(len(pid)),
                           mean_matching_pident=round(float(pid.mean()), 2) if len(pid) else None)
            rows.append(rec)
        if i % 25 == 0:
            print(f"  ...{i} samples", flush=True)

    out = pd.DataFrame(rows)
    out.to_csv(a.output, sep="\t", index=False)

    tp = out[(out["classification"] == "TRUE_POSITIVE") & out["mean_matching_pident"].notna()]
    print(f"\n=== TRUE_POSITIVE detections (tie-aware, percent_match >= {a.threshold:.0f}): {len(tp)} ===")
    print("mean matching %id distribution:")
    print(tp["mean_matching_pident"].describe().to_string())
    print("\nhow many TRUE_POSITIVE a 'mean matching %id >= T' gate would DROP:")
    for T in (80, 85, 90, 95):
        drop = tp[tp["mean_matching_pident"] < T]
        print(f"  gate >= {T:>2}% :  drops {len(drop):>4} of {len(tp)}  ({100*len(drop)/max(len(tp),1):.2f}%)")
    low = tp[tp["mean_matching_pident"] < 90].sort_values("mean_matching_pident")
    if len(low):
        print(f"\norganisms with mean matching %id < 90% (the ones a gate would put at risk):")
        print(low[["sample", "taxid", "expected_organism", "mean_matching_pident", "n_match"]].to_string(index=False))
    print(f"\nwrote {a.output}")


if __name__ == "__main__":
    main()
