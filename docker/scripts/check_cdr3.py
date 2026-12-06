#!/usr/bin/env python3
"""Check / normalize the CDR3 table handed to TABR-BERT, to avoid a whole-batch KeyError crash.

TABR-BERT (predict_tcr_pmhc_binding.py) performs **no validation at all** on its input:
  - allele is normalized by mhcnames and then looked up in mhcflurry.allele_sequences_homo.csv;
    a miss is a direct KeyError and the whole batch exits;
  - allele / cdr3 / peptide are each looked up character by character in AA[aa]; any non-amino-acid
    character other than 'X' (including lowercase, digits, '*', empty string) is likewise a
    KeyError and the whole batch exits.

So this script has to be run before anything goes into the model.

Usage:
    python3 check_cdr3.py <input table> [--out normalized.csv]
    python3 check_cdr3.py <input table> --report-only

Input: needs the cdr3, allele, peptide columns (delimiter auto-detected: tab / comma).
Output: the normalized CSV (three columns + optional sid/clone_count), plus a per-reason drop list.

Exit code: 0 = usable; 1 = fatal problem (missing column / no usable row).
"""
import argparse
import csv
import os
import re
import sys

AA = set("ARNDCQEGHILKMFPSTWYVX")
CDR3_RE = re.compile(r"[ARNDCQEGHILKMFPSTWYVX]{5,30}")      # tcr_maxlen=30
PEPTIDE_RE = re.compile(r"[ARNDCQEGHILKMFPSTWYVX]{8,15}")    # HLA-I 8-11, relaxed to 15

HERE = os.path.dirname(os.path.abspath(__file__))
ALLELE_DICT = os.path.join(HERE, "..", "refs", "models", "TABR-BERT",
                           "data", "mhcflurry.allele_sequences_homo.csv")


def sniff(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        head = f.readline()
    return "\t" if head.count("\t") > head.count(",") else ","


def load_alleles(dict_path):
    """Return {normalized allele: whether it is in the dictionary}. Returns None if the dictionary is missing."""
    if not os.path.exists(dict_path):
        return None
    with open(dict_path, newline="") as f:
        return {row["allele"] for row in csv.DictReader(f) if row.get("allele")}


def normalize(allele, mhcnames):
    """Mimic TABR-BERT's mhcnames.normalize_allele_name, raising on failure."""
    return mhcnames.normalize_allele_name(allele)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("input")
    ap.add_argument("--out", default=None)
    ap.add_argument("--allele-dict", default=ALLELE_DICT)
    ap.add_argument("--report-only", action="store_true")
    ap.add_argument("--cdr3-only", action="store_true",
                    help="validate the cdr3 column only, without requiring allele/peptide (for self-checks before loading a TCR repertoire)")
    args = ap.parse_args()

    delim = sniff(args.input)
    with open(args.input, newline="", encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f, delimiter=delim))
    if not rows:
        print("[ERR] input is empty: %s" % args.input)
        return 1

    cols = {c.lower(): c for c in (rows[0].keys() or [])}
    need = ("cdr3",) if args.cdr3_only else ("cdr3", "allele", "peptide")
    missing = [c for c in need if c not in cols]
    if missing:
        print("[ERR] missing columns %s; actual columns: %s" % (missing, list(rows[0].keys())))
        return 1

    known = load_alleles(args.allele_dict)
    try:
        import mhcnames
    except ImportError:
        mhcnames = None

    reasons = {"bad_cdr3": 0, "bad_peptide": 0, "allele_parse_fail": 0,
               "allele_not_in_dict": 0, "empty": 0}
    kept, alle_used, peptide_set = [], set(), set()

    for r in rows:
        cdr3 = (r[cols["cdr3"]] or "").strip()
        allele = (r[cols["allele"]] or "").strip() if "allele" in cols else ""
        peptide = (r[cols["peptide"]] or "").strip() if "peptide" in cols else ""
        if args.cdr3_only:
            if not cdr3:
                reasons["empty"] += 1
                continue
            if not CDR3_RE.fullmatch(cdr3):
                reasons["bad_cdr3"] += 1
                continue
            kept.append({"cdr3": cdr3})
            continue
        if not (cdr3 and allele and peptide):
            reasons["empty"] += 1
            continue
        if not CDR3_RE.fullmatch(cdr3):
            reasons["bad_cdr3"] += 1
            continue
        if not PEPTIDE_RE.fullmatch(peptide):
            reasons["bad_peptide"] += 1
            continue
        norm = allele
        if mhcnames is not None:
            try:
                norm = normalize(allele, mhcnames)
            except Exception:
                reasons["allele_parse_fail"] += 1
                continue
        if known is not None and norm not in known:
            reasons["allele_not_in_dict"] += 1
            continue
        kept.append({"cdr3": cdr3, "allele": norm, "peptide": peptide})
        alle_used.add(norm)
        peptide_set.add(peptide)

    total = len(rows)
    bad = sum(reasons.values())
    print("input %d rows (delimiter %r)" % (total, delim))
    print("usable %d rows / dropped %d rows" % (len(kept), bad))
    for k, v in reasons.items():
        if v:
            print("  - %-22s %d" % (k, v))
    print("covers %d allele(s): %s" % (len(alle_used), ", ".join(sorted(alle_used))))
    print("covers %d unique CDR3(s) / %d peptide(s)" % (len({r['cdr3'] for r in kept}), len(peptide_set)))
    if known is None:
        print("[warn] allele sequence dictionary not found, skipping dictionary check: %s" % args.allele_dict)
    if mhcnames is None:
        print("[warn] mhcnames not installed, skipping normalization check")

    if not args.report_only and args.out and kept:
        fields = ["cdr3"] if args.cdr3_only else ["cdr3", "allele", "peptide"]
        with open(args.out, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=fields)
            w.writeheader()
            w.writerows(kept)
        print("written: %s" % args.out)

    return 0 if kept else 1


if __name__ == "__main__":
    sys.exit(main())