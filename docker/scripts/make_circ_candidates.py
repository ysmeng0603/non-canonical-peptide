#!/usr/bin/env python3
"""Build the stage5 candidate peptide table (peptide x allele) from coding ORFs that span the BSJ.

Why only cross_bsj=True:
  Only peptides translated across the junction are candidates that are "unique to
  circular RNA". ORFs inside the body of the copy come from a linear segment, already
  present in the regular proteome, and are not a source of non-canonical peptides.

How peptides are cut (only windows covering the junction):
  Only those 8-11 mers **spanning the junction** are unique to circular RNA. Windows
  in an ORF that are far from the junction would be translated unchanged from the
  linear transcript and are not non-canonical peptides.
  filter_bsj_orf.py gives junc_nt, the position of the junction within the ORF
  nucleotide sequence (1-based); after converting to protein coordinates, keep only
  windows where "start <= junction <= end":
  - when the junction falls on a codon boundary, the window must contain the amino
    acids on both sides of the junction;
  - in general it suffices that the window's aa interval covers the neighbourhood of
    ceil(junc_nt/3).
  A single ORF thus contributes at most O(k) peptides instead of O(len(ORF)), keeping
  the scale manageable.

  An earlier version cut every k-mer of the whole ORF and a single 28 kb circRNA
  contributed 93k peptides (21% of the total); the vast majority were also obtainable
  from linear sequence, i.e. the wrong criterion.

Where the alleles come from:
  Read the typing results under stage3/hla/. <sample>.json holds arcasHLA output in
  the form {gene: [allele, ...]}. Deduplicate the alleles across the 5 samples and
  take the cartesian product with the peptides.
  Samples that failed typing ({}) naturally contribute no alleles.

Usage
-----
  make_circ_candidates.py --bsj <bsj_orf.txt> [--coding <coding_ids.txt>]
                          [--groups <sample_groups.tsv>] [--hla <hla_dir>]
                          [--out candidates.tsv] [--min 8] [--max 11]

Output
------
  peptide  allele  circ_id  orf_id  aa_start  aa_len  [plus extra cols]
"""
import argparse
import glob
import json
import os
import sys


def read_tsv(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            rows.append(dict(zip(header, f)))
    return rows


def collect_alleles(hla_dir):
    """Read stage3/hla/*.json and return {allele: [sample,...]}."""
    out = {}
    files = sorted(glob.glob(os.path.join(hla_dir, "*.json")))
    if not files:
        files = sorted(glob.glob(os.path.join(hla_dir, "**", "*.json"), recursive=True))
    for p in files:
        samp = os.path.basename(p).split(".")[0]
        try:
            d = json.load(open(p))
        except Exception:
            continue
        # arcasHLA output may be {gene: [alleles]} or {"A": [...], ...}
        vals = []
        if isinstance(d, dict):
            for k, v in d.items():
                if isinstance(v, list):
                    vals.extend(str(x) for x in v)
                elif isinstance(v, str):
                    vals.append(v)
        elif isinstance(d, list):
            vals = [str(x) for x in d]
        for a in vals:
            a = a.strip()
            if not a:
                continue
            a = normalize_allele(a)
            out.setdefault(a, []).append(samp)
    return out


def normalize_allele(a):
    """Normalize to the HLA-A*01:01 form (arcasHLA often outputs A*01:01:01:01 or HLA-A*01:01)."""
    a = a.strip()
    if not a.upper().startswith("HLA-"):
        a = "HLA-" + a
    a = a.replace("HLA-HLA-", "HLA-")
    # Drop the redundant typing fields: A*01:01:01:01 -> A*01:01
    head, _, rest = a.partition("*")
    if not rest:
        return a
    parts = rest.split(":")
    if len(parts) > 2:
        rest = ":".join(parts[:2])
    return f"{head}*{rest}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bsj", required=True)
    ap.add_argument("--coding", default="")
    ap.add_argument("--groups", default="")
    ap.add_argument("--hla", required=True)
    ap.add_argument("--out", default="candidates.tsv")
    ap.add_argument("--min", type=int, default=8)
    ap.add_argument("--max", type=int, default=11)
    a = ap.parse_args()

    if not os.path.exists(a.bsj):
        sys.exit(f"[ERR] cannot find {a.bsj}")

    rows = read_tsv(a.bsj)
    print(f"BSJ-spanning ORF records: {len(rows)}")

    # Keep only junction-spanning ones
    rows = [r for r in rows if r.get("cross_bsj", "").lower() == "true"]
    print(f"of which cross_bsj=True: {len(rows)}")

    # Optional: keep only circRNAs that pass the coding-potential filter
    if a.coding and os.path.exists(a.coding) and os.path.getsize(a.coding) > 0:
        # CPAT upper-cases sequence names, so compare in upper case here too
        ok = {l.strip().upper() for l in open(a.coding) if l.strip()}
        if ok:
            before = len(rows)
            # coding_ids are circRNA-level IDs (coding potential is judged on the whole
            # circular sequence), so match on circ_id; also try orf_id for compatibility
            # with other sources
            rows = [r for r in rows
                    if r.get("circ_id", "").upper() in ok
                    or r.get("orf_id", "").upper() in ok]
            print(f"Coding filter: {before} -> {len(rows)}")
        else:
            print("Coding filter: coding_ids is empty, skipping (keeping all)")

    alleles = collect_alleles(a.hla)
    print(f"HLA genotypes: {len(alleles)} alleles from "
          f"{len({s for v in alleles.values() for s in v})} samples")

    # Generate peptides (deduplicated: each peptide appears only once)
    peps = {}   # peptide -> (circ_id, orf_id, aa_start, aa_len)
    for r in rows:
        prot = r.get("protein", "")
        if not prot or "*" in prot or "X" in prot:
            continue
        # aa coordinate of the junction within the ORF (1-based). A junction-spanning
        # window = one whose two ends straddle this point.
        try:
            junc_nt = int(r.get("junc_nt", "0") or 0)
        except ValueError:
            junc_nt = 0
        if junc_nt <= 0:
            continue                      # without a junction position there is nothing to test, skip
        # Position of the last aa to the left of the junction (0-based index); the
        # window must cover it and the next one
        left = (junc_nt - 1) // 3          # 0-based aa index
        for k in range(a.min, a.max + 1):
            # Start i must satisfy i <= left <= i+k-1, i.e. left-k+1 <= i <= left
            for i in range(max(0, left - k + 1), min(left, len(prot) - k) + 1):
                if i + k > len(prot):
                    continue
                kmer = prot[i:i + k]
                if kmer not in peps:
                    peps[kmer] = (r.get("circ_id", ""), r.get("orf_id", ""), i + 1, k)

    print(f"Candidate peptides ({a.min}-{a.max} mer, covering the junction): {len(peps)}")

    if not peps:
        print("[warn] no candidate peptides, writing a header-only file")
        with open(a.out, "w") as fh:
            fh.write("peptide\tallele\tcirc_id\torf_id\taa_start\taa_len\n")
        return

    with open(a.out, "w") as fh:
        fh.write("peptide\tallele\tcirc_id\torf_id\taa_start\taa_len\n")
        n = 0
        for pep in sorted(peps):
            cid, oid, st, k = peps[pep]
            for al in sorted(alleles):
                fh.write(f"{pep}\t{al}\t{cid}\t{oid}\t{st}\t{k}\n")
                n += 1
    print(f"Wrote {n} rows -> {a.out}")


if __name__ == "__main__":
    main()