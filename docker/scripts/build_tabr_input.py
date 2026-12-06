#!/usr/bin/env python3
"""Cross (peptide, HLA) combinations with the TCR CDR3 repertoire to build the three-column table for TABR-BERT.

Inputs:
  - (peptide, allele) table: must have the peptide / allele columns
    (HLA_TAP.txt has to be converted to this format first)
  - CDR3 table: must have a cdr3 column
    (for a TRUST4 summary table, point --cdr3-col at the column name first)

Output: a three-column CSV with cdr3,allele,peptide, which can be fed directly to
      stage5_pmt.sh -r <table>
  or predict_tcr_pmhc_binding.py --input <table>

Because prediction is pair by pair, the row count is |peptides x alleles| x |CDR3|,
which can reach 10^6. Use --max-cdr3 / --max-pairs for a small trial run first,
then go to the full size.

Example usage (the authors' convention):
  python3 build_tabr_input.py \
      --pep allele_pep.tsv --cdr3 authored_cdr3.tsv \
      --out tabr_input.csv --max-pairs 5000
"""
import argparse
import csv
import os
import random
import re
import sys

AA = "ARNDCQEGHILKMFPSTWYVX"
CDR3_RE = re.compile(r"[%s]{5,30}" % AA)
PEP_RE = re.compile(r"[%s]{8,15}" % AA)


def sniff(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        head = f.readline()
    return "\t" if head.count("\t") > head.count(",") else ","


def read_table(path, need):
    """Read a table and check its columns. Returns (rows, cols)."""
    delim = sniff(path)
    with open(path, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter=delim))
    if not rows:
        sys.exit("[ERR] empty table: %s" % path)
    cols = {c.lower(): c for c in (rows[0].keys() or [])}
    # cols keys are already lowercased, so need must also be lowercase when compared
    # (otherwise --cdr3-col CDR3_amino_acids never matches)
    missing = [c for c in need if c.lower() not in cols]
    if missing:
        sys.exit("[ERR] %s lacks columns %s; actual columns: %s"
                 % (path, missing, list(rows[0].keys())))
    return rows, cols


def normalize_allele(a):
    """The authors write HLA-A11:303, the standard is HLA-A*11:303. Add the '*'. """
    a = a.strip()
    m = re.fullmatch(r"(HLA-[ABC])(\d.*)", a)
    if m:
        return "%s*%s" % (m.group(1), m.group(2))
    return a


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pep", required=True, help="with peptide,allele columns")
    ap.add_argument("--cdr3", required=True, help="with a cdr3 column")
    ap.add_argument("--out", required=True)
    ap.add_argument("--cdr3-col", default="cdr3")
    ap.add_argument("--max-cdr3", type=int, default=None, help="use only the first N deduplicated CDR3s")
    ap.add_argument("--max-pairs", type=int, default=None, help="randomly sample N pairs (fixed seed)")
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()

    prows, pcols = read_table(args.pep, ("peptide", "allele"))
    crows, ccols = read_table(args.cdr3, (args.cdr3_col,))

    # peptide x allele, deduplicated
    pairs = []
    seen = set()
    for r in prows:
        pep = (r[pcols["peptide"]] or "").strip()
        alle = normalize_allele(r[pcols["allele"]] or "")
        if not pep or not alle:
            continue
        if not PEP_RE.fullmatch(pep):
            continue
        key = (pep, alle)
        if key in seen:
            continue
        seen.add(key)
        pairs.append(key)

    # CDR3 deduplicated, order preserved
    cdr3s = []
    cseen = set()
    for r in crows:
        c = (r[ccols[args.cdr3_col.lower()]] or "").strip().replace("_", "")
        if not c or c in cseen:
            continue
        if not CDR3_RE.fullmatch(c):
            continue
        cseen.add(c)
        cdr3s.append(c)
    if args.max_cdr3:
        cdr3s = cdr3s[:args.max_cdr3]

    total = len(pairs) * len(cdr3s)
    print("peptide x allele %d combinations / CDR3 %d / theoretical %d pairs"
          % (len(pairs), len(cdr3s), total))

    def gen():
        for pep, alle in pairs:
            for c in cdr3s:
                yield (c, alle, pep)

    if args.max_pairs and args.max_pairs < total:
        # Sampling: precompute the set of flat indices to keep, then stream out in one pass.
        # Do not call set(idx) repeatedly inside the generator -- total can reach 10^6, which would be O(n*k).
        rng = random.Random(args.seed)
        keep = set(rng.sample(range(total), args.max_pairs))
        print("randomly sampling %d pairs (seed=%d)" % (args.max_pairs, args.seed))
        n = 0
        with open(args.out, "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["cdr3", "allele", "peptide"])
            i = 0
            n_c = len(cdr3s)
            for pep, alle in pairs:
                for c in cdr3s:
                    if i in keep:
                        w.writerow((c, alle, pep))
                        n += 1
                    i += 1
        print("wrote %d rows -> %s" % (n, args.out))
        return 0

    n = 0
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cdr3", "allele", "peptide"])
        for row in gen():
            w.writerow(row)
            n += 1
    print("wrote %d rows -> %s" % (n, args.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())