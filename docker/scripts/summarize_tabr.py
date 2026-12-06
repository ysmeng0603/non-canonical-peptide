#!/usr/bin/env python3
"""Summarize TABR-BERT results: given a merged.csv, emit the rank distribution + map back to circRNA.

Semantics of rank (see PROGRESS 9.5): each row compared only its "true pairing" against 1,000
healthy TCRs as background, once, and outputs (index+1)/1001. **It is a quantile, not a binding
probability**. So a conclusion can only say "ranks N-th among these 1,000 healthy TCRs", never
"binding rate 0.3%".

Usage:
  python3 summarize_tabr.py --merged OUT/merged.csv \
      --candidates work/result/stage2/circRNA/candidates.tsv \
      --top 20
"""
import argparse
import csv
import os
import sys
from collections import defaultdict


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--merged", required=True, help="csv merged by stage5_tabr_batch")
    ap.add_argument("--candidates", default=None,
                    help="circRNA candidates.tsv, used to map peptides back to circ_id/orf_id")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--out", default=None, help="write the top results as a tsv")
    args = ap.parse_args()

    rows = []
    with open(args.merged, newline="") as fh:
        for r in csv.DictReader(fh):
            try:
                rows.append((float(r["rank"]), r["cdr3"], r["allele"],
                             r["peptide"]))
            except (KeyError, ValueError):
                continue
    if not rows:
        sys.exit("[ERR] no valid rows read: %s" % args.merged)

    n = len(rows)
    ranks = sorted(x[0] for x in rows)
    tcr = {x[1] for x in rows}
    pep = {x[3] for x in rows}
    pair = {(x[3], x[2]) for x in rows}
    print("=== TABR-BERT summary ===")
    print("prediction rows: %d" % n)
    print("involved: %d CDR3(s) / %d peptide(s) / %d peptide-allele pair(s)"
          % (len(tcr), len(pep), len(pair)))

    print("\nrank quantiles:")
    for q in (0.01, 0.05, 0.10, 0.25, 0.50):
        print("  %5.0f%% quantile: %.4f" % (q * 100, ranks[int(q * (n - 1))]))
    print("  min: %.4f   median: %.4f   max: %.4f"
          % (ranks[0], ranks[n // 2], ranks[-1]))

    # The closer rank is to 0, the more it "looks like a true pairing". Thresholds follow the paper's
    # intuition and are only used for stratified display.
    print("\nthreshold tiers (pairs with rank < x, %d pairs total):" % n)
    for cut in (0.01, 0.02, 0.05, 0.10):
        k = sum(1 for r in ranks if r < cut)
        print("  rank < %-4.2f : %6d  (%5.2f%%)" % (cut, k, 100.0 * k / n))

    # Best result per peptide: compare sideways on the peptide axis to see which peptides "more easily find a paired TCR"
    best = {}
    for r, c, a, p in rows:          # order is rank, cdr3, allele, peptide
        key = (p, a)
        if key not in best or r < best[key][0]:
            best[key] = (r, c)
    per_pep = sorted(best.items(), key=lambda kv: kv[1][0])

    meta = {}
    if args.candidates and os.path.exists(args.candidates):
        with open(args.candidates, newline="") as fh:
            for row in csv.reader(fh, delimiter="\t"):
                if len(row) >= 6:
                    meta.setdefault(row[0], (row[2], row[3]))

    print("\n=== top %d peptide-allele pairs (by the pair's best rank) ===" % args.top)
    hdr = "%-12s %-12s %8s %-34s %s" % ("peptide", "allele", "rank", "circ_id", "cdr3")
    print(hdr)
    out = []
    for (p, a), (r, c) in per_pep[:args.top]:
        ci = meta.get(p, ("", ""))[0]
        print("%-12s %-12s %8.4f %-34s %s" % (p, a, r, ci, c))
        out.append((p, a, "%.4f" % r, ci, meta.get(p, ("", ""))[1], c))

    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["peptide", "allele", "rank", "circ_id", "orf_id", "cdr3"])
            w.writerows(out)
        print("\nwritten %s (%d rows)" % (args.out, len(out)))


if __name__ == "__main__":
    main()