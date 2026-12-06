#!/usr/bin/env python3
"""Merge circRNA calls from four tools and apply the consensus rule.

Consensus rule used in the paper: **circRNA_finder required + at least one other
tool supporting + BSJ >= 2 reads**. The four tools do not share the same
coordinate convention, which makes this the easiest place in the pipeline to
fail silently:

  | Tool             | start base | where the read count lives                |
  | ---------------- | ---------- | ----------------------------------------- |
  | circRNA_finder   | 0-based    | column 5, junction reads (**not _fw**)    |
  | find_circ        | 0-based    | column 5, n_reads                         |
  | CIRI2            | **1-based**| column 5, #junction_reads                 |
  | CIRCexplorer2    | 0-based    | **not reported** (known.txt score is 0/1/2)|

All four pitfalls below were hit in practice; three of them silently drop the
entire contribution of one tool:
  - circRNA_finder start incremented by 1 -> off by 1 bp against CIRCexplorer2,
    316 genuinely co-supported calls were split in two
  - find_circ start incremented by 1 -> same effect, find_circ contribution lost
  - CIRI2 strand read from p[10] (which is actually gene_id) -> falls back to
    ".", which never equals "+" or "-"
  - CIRI2 start not decremented (it is 1-based) -> 0 hits out of 169 calls;
    after subtracting 1, 123 hits

Input layout (stage1c output):
  <root>/tools/circRNA_finder/<SRR>.s_filteredJunctions.bed
  <root>/tools/find_circ/<SRR>.txt
  <root>/tools/CIRI2/<SRR>.txt
  <root>/tools/CIRCexplorer2/<SRR>.known.txt   (falls back to <SRR>.bed)

Output (written under <root> by default; pass a third argument to redirect it
and avoid writing into a read-only input directory):
  <root>/merged/<SRR>.circRNA.tsv
  <root>/summary.json

Usage: merge_circ_calls.py <root> [min_bsj] [outdir]
"""
import glob
import json
import os
import sys


def add(circs, key, tool, reads):
    d = circs.setdefault(key, {"tools": set(), "reads": 0})
    d["tools"].add(tool)
    try:
        d["reads"] = max(d["reads"], int(float(reads)))
    except (TypeError, ValueError):
        pass


def read_find_circ(circs, path):
    """find_circ: chr start end name n_reads strand ..., 0-based, **no +1**."""
    if not os.path.exists(path):
        return
    for line in open(path, errors="replace"):
        if line.startswith("#") or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 5:
            continue
        try:
            key = (p[0], int(p[1]), int(p[2]), p[5] if len(p) > 5 else ".")
        except ValueError:
            continue
        add(circs, key, "find_circ", p[4])


def read_circrna_finder(circs, root, srr):
    """circRNA_finder: BED6 chr start end name score strand, 0-based, **no +1**.

    WARNING: this is an easy trap. **Read `s_filteredJunctions.bed`, not
    `s_filteredJunctions_fw.bed`.**

    postProcessStarAlignment.pl emits three BED files (see its header):
      filteredJunctions.bed          col5 = spanning reads of all circular junctions
      s_filteredJunctions.bed        col5 = **junction spanning reads** (BSJ count) OK
      s_filteredJunctions_fw.bed     col5 = **forward spliced reads / 2** (NOT BSJ)

    The `_fw` file counts reads that are normally, forward spliced across both
    ends of a circular exon and divides by 2 (see the header comment of
    nrForwardSplicedReads.pl). That measures exon **expression level**, which is
    a completely different quantity from "how many reads cross the
    back-splice junction". The two can differ by more than an order of
    magnitude:

      chr2:189005349-189006259   _fw = 55,193   correct = 2
      SRR4785812 whole sample    _fw = 281,256  correct = 5,367

    Using `_fw` makes the BSJ>=2 threshold effectively inert: almost every
    candidate passes automatically, and circRNAs from highly expressed genes
    rank at the top (we were misled by numbers like 55,193 early on and took
    them for high-confidence circRNAs). All five samples were inflated, without
    exception.

    This function prefers `s_filteredJunctions.bed`; only if it is missing does
    it fall back to the `_fw` version, printing a warning (the BSJ counts are
    then unreliable and the calls are for reference only).
    """
    good = os.path.join(root, "tools", "circRNA_finder",
                        f"{srr}.s_filteredJunctions.bed")
    fallback = os.path.join(root, "tools", "circRNA_finder",
                            f"{srr}.s_filteredJunctions_fw.bed")
    if os.path.exists(good):
        path = good
    elif os.path.exists(fallback):
        path = fallback
        print(f"  [WARN] {srr}: s_filteredJunctions.bed missing, falling back to "
              f"the _fw version; that column is the forward-spliced read count, "
              f"not the BSJ count, so the BSJ threshold is unreliable",
              file=sys.stderr)
    else:
        return
    for line in open(path, errors="replace"):
        if line.startswith(("#", "track")) or not line.strip():
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 6:
            continue
        try:
            key = (p[0], int(p[1]), int(p[2]), p[5])
        except ValueError:
            continue
        add(circs, key, "circRNA_finder", p[4])


def read_ciri2(circs, path):
    """CIRI2: circRNA_ID chr start end #junction_reads ... gene_id strand ...

    Two pitfalls:
      1) strand is column 11 (index 10). Index 10 on its own is gene_id, so
         writing p[10] picks up "ENSG0000..." and falls back to ".", which never
         equals "+" or "-".
      2) start is **1-based** (the other three tools emit 0-based BED), so it
         must be decremented.
    The header has no leading "#", and column 1 is an ID of the form
    "chr1:1223244|1223968", so taking the chromosome from p[0] yields that ID.
    """
    if not os.path.exists(path):
        return
    for line in open(path, errors="replace"):
        p = line.rstrip("\n").split("\t")
        if len(p) < 5 or p[0].startswith("#") or p[0] == "circRNA_ID":
            continue
        try:
            chrom, start, end, n = p[1], int(p[2]), int(p[3]), p[4]
        except (ValueError, IndexError):
            continue
        strand = p[10] if len(p) > 10 and p[10] in ("+", "-") else "."
        add(circs, (chrom, start - 1, end, strand), "CIRI2", n)


def read_circexplorer2(circs, root, srr):
    """CIRCexplorer2: prefer known.txt (BED12), fall back to the parsed .bed.

    known.txt **does not report BSJ read counts**: [5] score was only ever
    observed as 0/1/2 and [13] blocks is a comma-separated string. Pass 0 here
    (i.e. do not contribute to the max-of-reads) and count these rows only as
    "CIRCexplorer2 supports". Otherwise a phantom count of 1-2 reads is injected
    and entries that never reach BSJ>=2 slip through.

    For the .bed fallback, note that the parsed products are all named
    FUSIONJUNC_x/y and **include real circRNAs** (back-spliced within a
    chromosome), so they cannot simply be filtered out by the FUSIONJUNC name;
    filter on start < end and same chromosome instead.
    """
    ce = os.path.join(root, "tools", "CIRCexplorer2", f"{srr}.known.txt")
    if os.path.exists(ce) and os.path.getsize(ce) > 0:
        for line in open(ce, errors="replace"):
            p = line.rstrip("\n").split("\t")
            if len(p) < 14 or p[1].startswith(("#", "track")):
                continue
            try:
                start, end = int(p[1]), int(p[2])
            except (ValueError, IndexError):
                continue
            if end <= start:
                continue
            add(circs, (p[0], start, end, p[5] if len(p) > 5 else "+"),
                "CIRCexplorer2", 0)
        return

    ce = os.path.join(root, "tools", "CIRCexplorer2", f"{srr}.bed")
    if not os.path.exists(ce):
        return
    for line in open(ce, errors="replace"):
        p = line.rstrip("\n").split("\t")
        if len(p) < 6 or p[0].startswith(("#", "track")):
            continue
        try:
            start, end = int(p[1]), int(p[2])
        except ValueError:
            continue
        if end <= start:
            continue
        add(circs, (p[0], start, end, p[5]), "CIRCexplorer2", 1)


def merge(root, min_bsj, outdir=None):
    samples = sorted({os.path.basename(f).split(".")[0]
                      for f in glob.glob(os.path.join(root, "tools", "*", "*.txt"))})
    summary = {}
    outdir = outdir or root
    os.makedirs(os.path.join(outdir, "merged"), exist_ok=True)

    for srr in samples:
        circs = {}
        read_find_circ(circs, os.path.join(root, "tools", "find_circ", f"{srr}.txt"))
        read_circrna_finder(circs, root, srr)
        read_ciri2(circs, os.path.join(root, "tools", "CIRI2", f"{srr}.txt"))
        read_circexplorer2(circs, root, srr)

        rows = []
        for (chrom, start, end, strand), d in circs.items():
            tools = d["tools"]
            # The BSJ>=min_bsj test is decided by tools that **report read counts**
            # (circRNA_finder/find_circ/CIRI2); CIRCexplorer2 only contributes
            # support and no count, so it cannot carry this threshold on its own.
            ok = ("circRNA_finder" in tools) and (len(tools) >= 2) and (d["reads"] >= min_bsj)
            if ok:
                rows.append({"chrom": chrom, "start": start, "end": end,
                             "strand": strand, "length": end - start + 1,
                             "bsj_reads": d["reads"], "n_tools": len(tools),
                             "tools": ",".join(sorted(tools))})

        out = os.path.join(outdir, "merged", f"{srr}.circRNA.tsv")
        cols = ["chrom", "start", "end", "strand", "length",
                "bsj_reads", "n_tools", "tools"]
        with open(out, "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in sorted(rows, key=lambda x: (-x["bsj_reads"])):
                fh.write("\t".join(str(r[c]) for c in cols) + "\n")

        summary[srr] = {
            "candidates_all_tools": len(circs),
            "passed": len(rows),
            "by_tool_count": {str(k): sum(1 for r in rows if r["n_tools"] == k)
                              for k in range(2, 5)},
        }
        print(f"  {srr}: {len(circs)} candidates from all tools, {len(rows)} passed")

    json.dump({"min_bsj": min_bsj, "samples": summary},
              open(os.path.join(outdir, "summary.json"), "w"),
              indent=2, ensure_ascii=False)
    print(f"\nRule: circRNA_finder required + >=1 other tool + BSJ >={min_bsj} reads")
    return summary


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    merge(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 2,
          sys.argv[3] if len(sys.argv) > 3 else None)