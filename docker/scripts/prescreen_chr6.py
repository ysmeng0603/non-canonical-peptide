#!/usr/bin/env python3
"""prescreen_chr6.py — HLA typing feasibility prescreen

Why this is needed: 2 of the 5 samples in this project failed HLA typing (SRR4785813 / SRR4785878).
The root cause was not insufficient sequencing depth (both were on the order of 65 million reads),
but abnormal read placement:
77% of SRR4785813's reads piled up near RPL30P3 (a ribosomal protein pseudogene) on chr2,
leaving only 0.07% on chr6, with just 78 thousand HLA read pairs (a normal sample has 3.82 million pairs, 49 times more).

This contamination happens randomly per sample and cannot be predicted from metadata, only measured.
So when adding samples, always run this script first instead of going straight into all 9 stages.

Usage:
    python3 prescreen_chr6.py --bam-dir work/result/stage1/bam
    python3 prescreen_chr6.py --bam-dir ... --out prescreen.tsv

Criteria (based on measurements from the 3 samples that succeeded):
    chr6 fraction >= 2.0%   -> PASS   most likely typeable
    0.5% <= fraction < 2%   -> MARGIN worth trying, but no guarantee
    fraction < 0.5%         -> FAIL   chr6 is squeezed out, typing will most likely fail
"""
import argparse
import csv
import os
import re
import subprocess
import sys

# idxstats output columns: refname, reflen, mapped, unmapped
def idxstats(bam, samtools="samtools"):
    """Return {refname: mapped_reads} and the number of reads mapped to chr6."""
    out = subprocess.run(
        [samtools, "idxstats", bam],
        capture_output=True, text=True, check=True,
    ).stdout
    per = {}
    for line in out.splitlines():
        f = line.split("\t")
        if len(f) < 4:
            continue
        try:
            per[f[0]] = int(f[2])
        except ValueError:
            continue
    return per


def classify(frac):
    if frac >= 0.02:
        return "PASS"
    if frac >= 0.005:
        return "MARGIN"
    return "FAIL"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam-dir", required=True, help="directory containing <SRR>.bam")
    ap.add_argument("--out", default="", help="output TSV (print only by default)")
    ap.add_argument("--min-chr6-frac", type=float, default=0.005,
                    help="below this value the verdict is FAIL (default 0.005)")
    ap.add_argument("--samtools", default="samtools",
                    help="path to the samtools executable (use the in-container path when not installed on the host)")
    args = ap.parse_args()

    bams = sorted(
        os.path.join(args.bam_dir, f)
        for f in os.listdir(args.bam_dir)
        if f.endswith(".bam") and not f.endswith(".tmp.bam")
    )
    if not bams:
        sys.exit("[ERR] no .bam under %s" % args.bam_dir)

    rows = []
    for bam in bams:
        srr = os.path.basename(bam)[:-4]
        # A .bai is needed; build one on the spot if it is missing
        if not os.path.exists(bam + ".bai"):
            print("[info] indexing %s" % srr, flush=True)
            subprocess.run([args.samtools, "index", "-@", "4", bam], check=True)
        per = idxstats(bam, args.samtools)
        total = sum(v for k, v in per.items() if k != "*")
        c6 = per.get("chr6", 0)
        # Look at the star row (unmapped) separately; it reflects contamination/alignment quality
        star = per.get("*", 0)
        frac = (c6 / total) if total else 0.0
        # The HLA region on chr6 is roughly at 29.5-33.0 Mb; flagstat cannot give that,
        # so the whole-chr6 fraction is used here as a proxy (empirically it correlates
        # strongly with arcasHLA success)
        verdict = classify(frac)
        if frac < args.min_chr6_frac:
            verdict = "FAIL"
        rows.append({
            "sample": srr,
            "total_mapped": total,
            "chr6_mapped": c6,
            "chr6_frac": frac,
            "unmapped_star": star,
            "verdict": verdict,
        })

    hdr = ["sample", "total_mapped", "chr6_mapped", "chr6_frac",
           "unmapped_star", "verdict"]
    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
            w.writeheader()
            for r in rows:
                w.writerow({**r, "chr6_frac": "%.4f" % r["chr6_frac"]})
        print("Wrote -> %s" % args.out)

    print("%-12s %14s %12s %8s %14s %8s" % (
        "sample", "mapped reads", "chr6", "chr6%", "unmapped", "verdict"))
    print("-" * 76)
    for r in rows:
        print("%-12s %14d %12d %7.3f%% %14d %8s" % (
            r["sample"], r["total_mapped"], r["chr6_mapped"],
            r["chr6_frac"] * 100, r["unmapped_star"], r["verdict"]))

    ok = sum(1 for r in rows if r["verdict"] != "FAIL")
    print("\nUsable %d / %d (PASS+MARGIN)" % (ok, len(rows)))
    print("Reference: chr6 fractions of successful samples in this project were 4.31% / 11.7% / 11.1%; "
          "failed samples were 0.07% / 0.24%")


if __name__ == "__main__":
    main()