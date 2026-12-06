#!/usr/bin/env python3
"""Search a FASTQ for reads matching the CDR3s given by the authors.

Approach: reverse-translate each CDR3 into an IUPAC degenerate nucleotide regex
and scan both the raw reads and their reverse complements. A hit means this
CDR3's sequence exists in the data as a read.

Usage:
  scan_cdr3_in_fastq.py --cdr3 <file> --fastq <fq> [--max-reads N] [--out <tsv>]
"""
import argparse
import re
import sys

# Amino acid -> IUPAC degenerate codon code
CODONS = {
    'A': 'GCN', 'R': 'CGN AGR', 'N': 'AAY', 'D': 'GAY', 'C': 'TGY',
    'Q': 'CAR', 'E': 'GAR', 'G': 'GGN', 'H': 'CAY', 'I': 'ATH',
    'L': 'CTN TTR', 'K': 'AAR', 'M': 'ATG', 'F': 'TTY', 'P': 'CCN',
    'S': 'TCN AGY', 'T': 'ACN', 'W': 'TGG', 'Y': 'TAY', 'V': 'GTN',
}
IUPAC = {
    'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T',
    'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC',
    'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT',
}


def aa_to_regex(aa):
    """Turn one CDR3 into a regex that can be handed straight to re (IUPAC degenerate codes expanded into character classes)."""
    parts = []
    for a in aa:
        choices = CODONS.get(a)
        if choices is None:
            return None
        codons = choices.split()
        merged = []
        for pos in range(3):
            # At this position every candidate codon may carry a degenerate code (e.g. N/Y/R), so expand to explicit bases first
            bases = set()
            for c in codons:
                bases |= set(IUPAC[c[pos]])
            bases = sorted(bases)
            merged.append(''.join(bases) if len(bases) == 1 else '[' + ''.join(bases) + ']')
        parts.append(''.join(merged))
    return ''.join(parts)


RC = str.maketrans('ACGTN', 'TGCAN')


def revcomp_regex(pat):
    """Reverse-complement a regex: split into tokens (character class or single base), complement each, then reverse the order."""
    tokens = []
    i = 0
    while i < len(pat):
        if pat[i] == '[':
            j = pat.index(']', i)
            tokens.append(pat[i:j + 1])
            i = j + 1
        else:
            tokens.append(pat[i])
            i += 1
    comp = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    out = []
    for t in reversed(tokens):
        if t.startswith('['):
            inner = t[1:-1]
            out.append('[' + ''.join(sorted(comp[b] for b in inner)) + ']')
        else:
            out.append(comp[t])
    return ''.join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cdr3', required=True)
    ap.add_argument('--fastq', required=True)
    ap.add_argument('--max-reads', type=int, default=0, help='0=all')
    ap.add_argument('--out', default=None)
    args = ap.parse_args()

    cdr3s = []
    for line in open(args.cdr3):
        s = line.strip().replace('_', '')
        if len(s) >= 5:
            cdr3s.append(s)
    print(f'[input] {len(cdr3s)} CDR3(s)', file=sys.stderr)

    # Compile regexes: one per CDR3, recording (cdr3, forward_re, reverse_re)
    compiled = []
    for s in cdr3s:
        pat = aa_to_regex(s)
        if not pat:
            print(f'[skip] {s} contains non-standard amino acids', file=sys.stderr)
            continue
        compiled.append((s, re.compile(pat), re.compile(revcomp_regex(pat))))
    print(f'[compile] {len(compiled)} valid regex(es)', file=sys.stderr)

    out = open(args.out, 'w') if args.out else sys.stdout
    out.write('read_id\tcdr3\tstrand\tread_seq\n')

    hits = {s: [0, 0] for s, _, _ in compiled}
    n = 0
    with open(args.fastq) as fh:
        while True:
            h = fh.readline()
            if not h:
                break
            seq = fh.readline().strip()
            fh.readline()
            fh.readline()
            n += 1
            if args.max_reads and n > args.max_reads:
                break
            up = seq.upper()
            for s, fre, rre in compiled:
                if fre.search(up):
                    hits[s][0] += 1
                    out.write(f'{h.split()[0][1:]}\t{s}\t+\t{seq}\n')
                elif rre.search(up):
                    hits[s][1] += 1
                    out.write(f'{h.split()[0][1:]}\t{s}\t-\t{seq}\n')
            if n % 1000000 == 0:
                found = sum(1 for v in hits.values() if v[0] + v[1])
                print(f'[progress] {n:,} reads, {found}/{len(compiled)} CDR3(s) hit',
                      file=sys.stderr)

    if args.out:
        out.close()
    print(f'\n[done] scanned {n:,} reads', file=sys.stderr)
    f_hit = sum(1 for v in hits.values() if v[0] + v[1])
    print(f'[result] {f_hit} of 150 found in reads', file=sys.stderr)
    for s, v in hits.items():
        if v[0] + v[1]:
            print(f'  {s}\tforward {v[0]}\treverse {v[1]}', file=sys.stderr)


if __name__ == '__main__':
    main()