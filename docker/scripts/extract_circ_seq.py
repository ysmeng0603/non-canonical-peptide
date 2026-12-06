#!/usr/bin/env python3
"""Extract circular sequences from the merged circRNA table + a genomic FASTA.

Why "repeat 4 times":
  CircRNA translation can wrap around across the BSJ (back-splice junction), and a
  single ORF may cross the junction several times. To avoid missing junction-spanning
  ORFs, upstream repeats the circular sequence 4 times before feeding it to ORFfinder
  (upstream directory name is literally seq_repeat_4). Repeating N times ensures that
  an "ORF spanning the BSJ" appears intact inside the linearized sequence.

With a single-copy length L, 4 repeats give 4L. This script writes two files:
  repeat.fa   4 tandem copies, for ORFfinder
  single.fa   single copy, for CPAT / CPC2 / IRESfinder
              (the coding-potential models were trained on single transcripts;
              repetition changes the length features)

Input table format (stage1 output merged/<SRR>.circRNA.tsv):
  chrom  start  end  strand  length  bsj_reads  n_tools  tools
  start/end are 1-based closed intervals; strand is + or - (- needs reverse complement).

Usage:
  extract_circ_seq.py <genome.fa[.gz]> <merged.tsv> <outdir> [--repeat 4] [--min-len 200]
"""
import argparse
import gzip
import os
import sys

RC = str.maketrans("ACGTN", "TGCAN")


def open_maybe_gz(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def load_fasta(path, wanted):
    """Load only the chromosomes listed in wanted, so the 3 GB genome is not held fully in memory."""
    seqs, name, buf = {}, None, []
    with open_maybe_gz(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name in wanted:
                    seqs[name] = "".join(buf).upper()
                name = line[1:].split()[0]
                buf = []
            elif name in wanted:
                buf.append(line.strip())
    if name in wanted:
        seqs[name] = "".join(buf).upper()
    return seqs


def revcomp(s):
    return s.translate(RC)[::-1]


def wrap(seq, width=60):
    return "\n".join(seq[i:i + width] for i in range(0, len(seq), width))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("genome")
    ap.add_argument("tsv")
    ap.add_argument("outdir")
    ap.add_argument("--repeat", type=int, default=4,
                    help="number of repeats of the circular sequence (default 4, matching upstream seq_repeat_4)")
    ap.add_argument("--min-len", type=int, default=200,
                    help="minimum circular sequence length (default 200 bp)")
    a = ap.parse_args()

    rows = []
    with open(a.tsv) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        need = {"chrom", "start", "end", "strand"}
        if not need.issubset(header):
            sys.exit(f"[ERR] missing columns {sorted(need - set(header))}, actual columns {header}")
        idx = {k: header.index(k) for k in need}
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            start, end = int(f[idx["start"]]), int(f[idx["end"]])
            if end - start + 1 < a.min_len:
                continue
            rows.append((f[idx["chrom"]], start, end, f[idx["strand"]]))

    print(f"Read {len(rows)} circRNAs (>= {a.min_len} bp)")
    chroms = sorted({r[0] for r in rows})
    print(f"Involving {len(chroms)} chromosomes")
    genome = load_fasta(a.genome, set(chroms))
    missing = [c for c in chroms if c not in genome]
    if missing:
        print(f"[WARN] these chromosomes are missing from the genome: {missing[:5]}", file=sys.stderr)

    os.makedirs(a.outdir, exist_ok=True)
    n_ok = n_skip = 0
    with open(os.path.join(a.outdir, "repeat.fa"), "w") as f1, \
         open(os.path.join(a.outdir, "single.fa"), "w") as f0:
        for chrom, start, end, strand in rows:
            g = genome.get(chrom)
            if g is None:
                n_skip += 1
                continue
            seq = g[start - 1:end]
            if len(seq) != end - start + 1:
                n_skip += 1          # coordinates run past the end of the chromosome
                continue
            if strand == "-":
                seq = revcomp(seq)
            cid = f"circ_{chrom}_{start}_{end}_{'m' if strand == '-' else 'p'}"
            f1.write(f">{cid}\n{wrap(seq * a.repeat)}\n")
            f0.write(f">{cid}\n{wrap(seq)}\n")
            n_ok += 1

    print(f"Wrote {n_ok} (skipped {n_skip})")
    print(f"  {a.outdir}/repeat.fa  ({a.repeat} tandem copies, for ORFfinder)")
    print(f"  {a.outdir}/single.fa  (single copy, for CPAT/CPC2/IRESfinder)")


if __name__ == "__main__":
    main()