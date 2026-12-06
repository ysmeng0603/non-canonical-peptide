#!/usr/bin/env python3
"""make_as_candidates.py — turn the NetMHCpan results of the AS (alternative splicing) branch into a candidate table that stage5 can consume.

Background
----------
`stage2_orf.sh` -> `stage3_tasks.py` already ran the AS branch through NetMHCpan,
producing `work/result/stage3/binding/<unit>/<unit>_binding.tsv` (about 600k lines),
but this path was never hooked up to `stage5_pmt.sh` — stage5 only ever consumed
peptides from the circRNA branch. This script closes that gap.

Usage
-----
  python3 make_as_candidates.py [--binding-dir DIR] [--out FILE] [--max-rank 2.0]

Output
------
  work/result/stage2/as/bound_candidates.tsv
    columns: peptide  allele  unit  source_id  rank_EL  score_EL
    - keep only rank_EL < --max-rank (paper criterion: EL_Rank < 2)
    - the same (peptide, allele) may come from several units; keep one row with the
      best rank_EL and merge the units / source_ids it appeared in with ';',
      so provenance is not lost

Why it is needed
----------------
1. Closing the loop: until now the candidate peptides of the AS branch never reached
   NetChop/DeepTAP/TABR-BERT.
2. Allele naming: on the AS side alleles look like `HLA-A*0301` (no colon), while the
   mhcnames parser used by TABR-BERT only accepts `HLA-A*03:01`; without
   normalisation it raises AlleleParseError outright. Rewritten uniformly here.

Caveats
-------
`rank_EL` is the NetMHCpan percentile rank (lower is stronger), not a binding probability.
"""
import argparse
import csv
import glob
import json
import os
import re
import sys
from collections import defaultdict

# HLA-A*0301 / A*1101 -> HLA-A*03:01 form
PAT_NO_COLON = re.compile(r"^(?:HLA-)?([ABC])\*?(\d{2,3})(\d{2})([A-Z]*)$")
PAT_KEY = re.compile(r"^(?:HLA-)?([ABC])\*(\d+):(\d+)([A-Z]*)$")


def load_genotype(genotype_dir):
    """Build a (gene, digits) -> canonical name map from the arcasHLA typing results.

    Why it is needed: on the AS side the allele is NetMHCpan's compact spelling, and
    **how the digits are split is not consistent** —
        HLA-A*0301  = A*03:01   (2+2)
        HLA-A*1110  = A*11:10   (2+2 also works, but the group can also be written with 3 digits)
        HLA-A*11303 = A*11:303  (2+3)
    Guessing purely from digit counts gets it wrong, so real typings are the only way
    to disambiguate.
    """
    mapping = {}
    for f in glob.glob(os.path.join(genotype_dir, "*.genotype.json")):
        try:
            with open(f) as fh:
                d = json.load(fh)
        except (OSError, ValueError):
            continue
        if not isinstance(d, dict):
            continue
        for gene, alleles in d.items():
            if not isinstance(alleles, list):
                continue
            for full in alleles:
                m = PAT_KEY.match((full or "").strip().upper())
                if not m:
                    continue
                g, x, y, suf = m.groups()
                # Compact key: gene + all digits concatenated, avoiding the field-width ambiguity
                mapping[(g, x + y + suf)] = "HLA-%s*%s:%s%s" % (g, x, y, suf)
    return mapping


def normalize_allele(a, known=None):
    """Normalize the various spellings to HLA-A*03:01. Returns None when unrecognised.

    Prefer the real typing table (known) for disambiguation; only fall back to a 2+2
    split when nothing matches.
    """
    a = (a or "").strip().upper()
    if not a:
        return None

    # 1) Already has a colon: just canonicalize it
    m = PAT_KEY.match(a)
    if m:
        return "HLA-%s*%s:%s%s" % m.groups()

    # 2) Compact spelling: if the typing table has it, trust the typing table (avoids
    #    mis-splitting 40421 into 404:21)
    m = PAT_NO_COLON.match(a)
    if m:
        g, x, y, suf = m.groups()
        digits = x + y
        if known:
            # Try an exact match first (with suffix), then one ignoring the suffix:
            # the typing-table key for B*404:21 is the compact form 40421Q, while the
            # input usually drops the Q
            for key in ((g, digits + suf), (g, digits)):
                if key in known:
                    return known[key]
            # Also accept a typing-table key whose three digit groups concatenate to the
            # input digit string
            for (kg, kc), full in known.items():
                if kg == g and kc.rstrip("ABCDEFGHIJKLMNOPQRSTUVWXYZ") == digits:
                    return full
        return "HLA-%s*%s:%s%s" % (g, x, y, suf)
    return None


def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    root = os.path.dirname(here)
    ap.add_argument("--binding-dir", default=os.path.join(root, "work/result/stage3/binding"))
    ap.add_argument("--genotype-dir", default=os.path.join(root, "work/result/stage3/hla"),
                    help="arcasHLA typing directory, used to disambiguate compact allele spellings (strongly recommended)")
    ap.add_argument("--out", default=os.path.join(root, "work/result/stage2/as/bound_candidates.tsv"))
    ap.add_argument("--max-rank", type=float, default=2.0)
    args = ap.parse_args()

    known = load_genotype(args.genotype_dir) if args.genotype_dir else {}
    if known:
        print("Loaded %d alleles from typing table" % len(known))

    files = sorted(glob.glob(os.path.join(args.binding_dir, "*", "*_binding.tsv")))
    if not files:
        sys.exit("[ERR] no *_binding.tsv found under %s" % args.binding_dir)

    # (peptide, allele) -> aggregated info
    best = {}
    units = defaultdict(set)
    srcs = defaultdict(set)
    n_total = 0
    n_rank_ok = 0
    n_bad_allele = 0
    bad_examples = []

    for f in files:
        with open(f) as fh:
            rdr = csv.DictReader(fh, delimiter="\t")
            for row in rdr:
                n_total += 1
                try:
                    rank = float(row["rank_EL"])
                except (KeyError, TypeError, ValueError):
                    continue
                if rank >= args.max_rank:
                    continue
                n_rank_ok += 1

                pep = (row.get("peptide") or "").strip().upper()
                if not pep:
                    continue
                al = normalize_allele(row.get("allele"), known)
                if al is None:
                    n_bad_allele += 1
                    if len(bad_examples) < 5:
                        bad_examples.append(row.get("allele"))
                    continue

                key = (pep, al)
                units[key].add(row.get("unit", ""))
                srcs[key].add(row.get("source_id", ""))
                if key not in best or rank < best[key][0]:
                    best[key] = (rank, row.get("score_EL", ""))

    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["peptide", "allele", "unit", "source_id", "rank_EL", "score_EL"])
        for (pep, al), (rank, score) in sorted(best.items(), key=lambda kv: kv[1][0]):
            w.writerow([pep, al,
                        ";".join(sorted(x for x in units[(pep, al)] if x)),
                        ";".join(sorted(x for x in srcs[(pep, al)] if x)),
                        "%.4g" % rank, score])

    peps = {p for p, _ in best}
    als = {a for _, a in best}
    print("Read %d binding files" % len(files))
    print("Total rows %d -> rank_EL<%g: %d" % (n_total, args.max_rank, n_rank_ok))
    if n_bad_allele:
        print("[warn] dropped %d rows with unparsable allele, e.g.: %s" % (n_bad_allele, bad_examples))
    print("Unique (peptide,allele) pairs after dedup: %d" % len(best))
    print("Unique peptides %d / unique alleles %d" % (len(peps), len(als)))
    print("Allele list: %s" % ", ".join(sorted(als)))
    print("Written -> %s" % args.out)


if __name__ == "__main__":
    main()