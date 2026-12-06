#!/usr/bin/env python3
"""Select ORFs that span the BSJ (back-splice junction).

Background
----------
A circRNA can be translated around the circle. To keep ORFs spanning the junction from
being truncated at the ends of the sequence, we repeat the circular sequence of
single-copy length L N times (upstream N=4) and run ORFfinder on the resulting
linear sequence of length N*L.

But that also counts ORFs that "were already inside one copy" -- those are not specific
to circular RNA. So the filter goes the other way: **an ORF must cross at least one copy
boundary k*L (k=1..N-1)**.

Criterion
---------
Coordinates come from the interval in the ORFfinder output header (1-based, inclusive):
    >lcl|<circid>:<start>-<end> ORF<n>_<circid>:<s>:<e>
ORF crosses the junction  <=>  floor((lo-1)/L) != floor((hi-1)/L)
(i.e. start and end fall in different copies; lo/hi are the two interval ends, and for
minus-strand ORFs the coordinates are decreasing)

**Additional constraint: an ORF cannot be longer than the single-copy length L.**
Circular RNA translation can go around at most once, so a real ORF is at most L long.
Without this constraint, short circRNAs on a 4x tandem sequence show the artefact of
"one ORF reading all the way through 4 copies" (the longest observed was 4592 aa =
4.0 x the 3456 bp of the circRNA it belongs to); such ORFs cross several junctions and
simply do not exist on a single circle. With the constraint in place, a junction-spanning
ORF crosses at most 1 junction, which is biologically sensible.

Judging by coordinates rather than by searching the sequence: a repeated sequence hits
multiple positions within a single copy, whereas the coordinates are unambiguous.

Input
-----
  single.fa   single-copy sequences (source of L)
  orf_nt.fa   ORFfinder -outfmt 1 output
  repeat      number of repeats (default 4)

Output (TSV, all ORFs, with a cross_bsj flag)
-----------
  circ_id  orf_id  nt_start  nt_end  nt_len  aa_len  cross_bsj  copy_index
  strand  junc_nt  protein
junc_nt is the position of the junction within the ORF nucleotide sequence (1-based, 0
when the ORF crosses the junction); downstream uses it to decide which 8-11 mer windows
actually cover the junction.
nt_start/nt_end are a 1-based inclusive interval in the repeat coordinate system;
copy_index is the index of the copy containing the start (0-based), and when the ORF
crosses the junction it equals the copy just before the end copy.

Usage
-----
  filter_bsj_orf.py <single.fa> <orf_nt.fa> [repeat=4]
"""
import re
import sys

CODON = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

# >lcl|circ_chr2_1_500_m:76-108 ORF1_circ_chr2_1_500_m:75:107          (plus strand)
# >lcl|circ_chr2_1_500_m:c23004-22957 ORF201_circ_...:23003:22956     (minus strand, c prefix and s>e)
# Note that read_fasta has already stripped the leading >, so matching starts at lcl.
# Greedy .+ rather than .+? is intentional: it must consume everything up to the **last**
# colon, otherwise the digits of the coordinates would be swallowed into cid.
HDR = re.compile(r'^lcl\|(?P<cid>.+):(?P<strand>c?)(?P<a>\d+)-(?P<b>\d+)\s+(?P<rest>.*)$')


def read_fasta(path):
    out, name, buf = [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    out.append((name, "".join(buf).upper()))
                name = line[1:].rstrip("\n")
                buf = []
            elif name is not None:
                buf.append(line.strip())
    if name is not None:
        out.append((name, "".join(buf).upper()))
    return out


def translate(nt):
    return "".join(CODON.get(nt[i:i + 3], 'X') for i in range(0, len(nt) - 2, 3))


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    single_fa, orf_fa = sys.argv[1], sys.argv[2]
    repeat = int(sys.argv[3]) if len(sys.argv) > 3 else 4

    L = {cid: len(seq) for cid, seq in read_fasta(single_fa)}
    if not L:
        sys.exit("[ERR] single.fa is empty")

    orfs = read_fasta(orf_fa)
    print(f"# single-copy sequences: {len(L)}", file=sys.stderr)
    print(f"# ORFfinder output: {len(orfs)}", file=sys.stderr)

    print("circ_id\torf_id\tnt_start\tnt_end\tnt_len\taa_len\tcross_bsj\tcopy_index\tstrand\tjunc_nt\tprotein")
    n_cross = n_in = n_bad = n_toolong = 0
    # The same ORF appears once in each of the 4 copies, with identical sequence and length.
    # Without deduplication, downstream tools (NetChop/NetMHCpan) would count the same
    # peptide 4 times, so deduplicate by (circ_id, strand, protein) and keep the entry with
    # the smallest coordinates.
    seen = {}
    order = []
    for name, oseq in orfs:
        m = HDR.match(name)
        if not m:
            n_bad += 1
            continue
        cid = m.group("cid")
        a, b = int(m.group("a")), int(m.group("b"))
        strand = m.group("strand") or "+"
        if cid not in L:
            n_bad += 1
            continue
        l = L[cid]
        # Minus-strand ORFs have decreasing coordinates (c23004-22957); normalise to [lo, hi]
        # before computing the interval
        lo, hi = (a, b) if a <= b else (b, a)
        # An ORF longer than L does not exist on a single circle (it reads through several
        # copies), so drop it outright
        if hi - lo + 1 > l:
            n_toolong += 1
            continue
        # 1-based inclusive interval -> 0-based
        copy_s = (lo - 1) // l
        copy_e = (hi - 1) // l
        cross = copy_s != copy_e
        if cross:
            n_cross += 1
        else:
            n_in += 1
        # The -outfmt 1 output of ORFfinder is **already in mRNA orientation**: for
        # minus-strand ORFs it gives the reverse complement of the 4x coordinate slice
        # (verified empirically), so it can be translated directly here -- do **not**
        # reverse-complement again.
        prot = translate(oseq)
        if prot.endswith('*'):
            prot = prot[:-1]
        key = (cid, strand, prot)
        # nt position of the junction within the ORF (1-based): the ORF starts at lo and
        # the first copy boundary is at (copy_s+1)*l
        junc_nt = (copy_s + 1) * l - lo + 1 if cross else 0
        rec = (lo, hi, m.group('rest').split()[0], len(prot), cross, copy_s,
               strand, prot, junc_nt)
        if key not in seen:
            seen[key] = rec
            order.append(key)
        elif lo < seen[key][0]:
            seen[key] = rec          # keep the smallest coordinates (i.e. the copy in the first repeat)

    n_dup = (n_cross + n_in) - len(order)
    for key in order:
        lo, hi, oid, aalen, cross, copy_s, strand, prot, junc_nt = seen[key]
        print(f"{key[0]}\t{oid}\t{lo}\t{hi}\t{hi - lo + 1}\t{aalen}\t"
              f"{'True' if cross else 'False'}\t{copy_s}\t{strand}\t{junc_nt}\t{prot}")

    print(f"# discarded as too long (> single-copy length): {n_toolong}", file=sys.stderr)
    print(f"# cross BSJ: {n_cross}", file=sys.stderr)
    print(f"# within one copy: {n_in}", file=sys.stderr)
    print(f"# duplicate entries (deduplicated): {n_dup}", file=sys.stderr)
    print(f"# unique ORFs after deduplication: {len(order)}", file=sys.stderr)
    print(f"# unparseable headers: {n_bad}", file=sys.stderr)


if __name__ == "__main__":
    main()