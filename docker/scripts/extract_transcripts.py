#!/usr/bin/env python3
"""Extract transcript sequences from a GTF + genomic FASTA (spliced by exon, reverse-complemented on the minus strand).

Why not gffread -w:
  The FASTA written by gffread has inconsistent line widths inside each record
  (line breaks at exon boundaries), which makes downstream ORFfinder / CPAT / pyfaidx
  fail with
  "sequence lines in a FASTA record must have the same length".
  We splice here ourselves and wrap uniformly at 60 columns.

Three modes (mutually exclusive, id_list / type_regex pick one):

  1. Select by gene_type from the full GENCODE annotation (the original use):
       extract_transcripts.py <genome> <gencode.gtf.gz> <gene_type_regex> <out.fa> [max_n]

  2. Select by transcript_id list from **any** GTF (plain or gzipped) (StringTie/gffcompare
     results and filtered subset GTFs both use this):
       extract_transcripts.py <genome> <any.gtf[.gz]> --ids <id_list.txt> <out.fa>

  3. Take **all** transcripts present in the GTF (when the GTF was pre-filtered):
       extract_transcripts.py <genome> <any.gtf[.gz]> --all <out.fa>

FASTA header: `>transcript_ID` (matches the seq_ID of CPAT / CPC2, so downstream sides can join directly on ID).
"""
import sys, gzip, re, collections


def open_gtf(path):
    """Decide by extension whether to gunzip."""
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def iter_gtf(path):
    """Parse the GTF line by line, yielding only (kind, tid, chrom, strand, start0, end).

    gene lines are collected too: they are used to build the transcript -> gene mapping
    (the pseudogene branch maps back from gene-level DESeq2 results to transcripts, and
    the lncRNA branch needs gene_name).
    """
    with open_gtf(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            feat = p[2]
            if feat not in ("transcript", "exon"):
                continue
            m = re.search(r'transcript_id "([^"]+)"', p[8])
            if not m:
                continue
            tid = m.group(1)
            if feat == "transcript":
                g = re.search(r'gene_id "([^"]+)"', p[8])
                n = re.search(r'gene_name "([^"]+)"', p[8])
                yield ("transcript", tid, p[0], p[6], None, None,
                       g.group(1) if g else "", n.group(1) if n else "")
            else:
                yield ("exon", tid, p[0], p[6], int(p[3]) - 1, int(p[4]), "", "")


def load_ids(path):
    ids = set()
    with open(path) as fh:
        for line in fh:
            tok = line.strip().split("\t")[0].strip()
            if tok and not tok.startswith("#"):
                ids.add(tok)
    return ids


def read_genome(path, chroms_needed):
    """Keep only the chromosomes that are needed to save memory (the whole decompressed GRCh38 genome is ~3.1 GB)."""
    seqs, name, buf = {}, None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name and name in chroms_needed:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                buf = []
            elif name in chroms_needed:
                buf.append(line.strip())
        if name and name in chroms_needed:
            seqs[name] = "".join(buf)
    return seqs


def main():
    if len(sys.argv) < 5:
        sys.exit(__doc__)
    genome_path, gtf_path = sys.argv[1], sys.argv[2]

    # Parse the selection mode
    if sys.argv[3] == "--ids":
        id_list, out_path = sys.argv[4], sys.argv[5]
        want = load_ids(id_list)
        max_n = int(sys.argv[6]) if len(sys.argv) > 6 else 0
        print(f"ID list: {len(want)}" f" entries -> {id_list}", file=sys.stderr)
        keep = lambda tid, meta: tid in want
    elif sys.argv[3] == "--all":
        out_path = sys.argv[4]
        max_n = int(sys.argv[5]) if len(sys.argv) > 5 else 0
        want = None
        keep = lambda tid, meta: True
    else:
        type_re, out_path = sys.argv[3], sys.argv[4]
        max_n = int(sys.argv[5]) if len(sys.argv) > 5 else 0
        # The criterion is gene_type (the authoritative GENCODE classification), not the gene
        # name — in v49, 2,355 of the 35,034 genes with gene_type="lncRNA" have names
        # containing "pseudogene"; an extra grep -v pseudogene would wrongly drop those 2,355.
        pat = re.compile(r'gene_type "(' + type_re + r')"')
        gtxt = gzip.open(gtf_path, "rt") if gtf_path.endswith(".gz") else open(gtf_path)
        keep_ids = set()
        with gtxt as fh:
            for line in fh:
                if line.startswith("#") or "\ttranscript\t" not in line:
                    continue
                if pat.search(line):
                    m = re.search(r'transcript_id "([^"]+)"', line)
                    if m:
                        keep_ids.add(m.group(1))
        want = keep_ids
        print(f"Transcripts matching gene_type: {len(keep_ids)}" f" transcripts", file=sys.stderr)
        keep = lambda tid, meta: tid in want

    # --- Pass 1: collect exons and metadata ----------------------------------
    exons = collections.OrderedDict()   # tid -> [(start0, end)]
    meta = {}                           # tid -> (chrom, strand, gene_id, gene_name)
    for kind, tid, chrom, strand, s, e, gid, gname in iter_gtf(gtf_path):
        if kind == "transcript":
            if tid not in meta:
                meta[tid] = (chrom, strand, gid, gname)
                exons[tid] = []
        else:
            if tid in exons:
                exons[tid].append((s, e))

    # Keep only the selected transcripts
    tids = [t for t in exons if keep(t, meta.get(t))]
    # Order: GTF order of appearance (the original per-gene-type extraction used the same order)
    if max_n:
        tids = tids[:max_n]
    print(f"Transcripts to extract: {len(tids)}" f" transcripts", file=sys.stderr)

    chroms = {meta[t][0] for t in tids if t in meta}
    seqs = read_genome(genome_path, chroms)
    print(f"Genome chromosomes loaded: {len(seqs)} (needed {len(chroms)})", file=sys.stderr)

    # --- Pass 2: splice sequences -------------------------------------------
    n_out = 0
    with open(out_path, "w") as fh:
        for tid in tids:
            ex = exons.get(tid) or []
            if not ex:
                continue
            chrom, strand, _, _ = meta[tid]
            if chrom not in seqs:
                continue
            ex.sort()
            s = "".join(seqs[chrom][a:b] for a, b in ex)
            if strand == "-":
                s = s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]
            fh.write(">" + tid + "\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
            n_out += 1

    print(f"Transcripts written: {n_out} -> {out_path}", file=sys.stderr)

    # Missing IDs (useful in --ids mode: shows which IDs in the list are absent from the GTF)
    if want is not None and not max_n:
        missing = len(want) - n_out
        if missing:
            print(f"[warn] {missing} IDs matched no sequence (not in GTF / no exon)", file=sys.stderr)


if __name__ == "__main__":
    main()