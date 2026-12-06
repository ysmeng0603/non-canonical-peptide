#!/usr/bin/env bash
# Build the TRUST4 reference files (human TCR) from the IMGT GENEDB.
#
# Why not TRUST4's official BuildImgtAnnot.pl:
#   it filters species with $cols[2] =~ /$species/, but the "split-gene stitching"
#   uses $prevId/$prevGeneName, which concatenates across species, so the generated
#   TRBV entries average only tens of bp (normally ~285 bp); the reference is
#   fragmented and TRUST4 cannot assemble TCRs.
#
# Another pitfall: IMGT only publishes the WithGaps version, whose sequences contain
#   '.' gap characters in 11.7% of positions. Indexing k-mers on that directly yields
#   lots of false positives, so the gaps must be removed first.
#
# Usage:
#   ./scripts/build_trust4_ref.sh              # build TRB (recommended; use this for TCR work)
#   ./scripts/build_trust4_ref.sh --all-tcr    # build all of TRA/TRB/TRD/TRG
#
# Artifacts: refs/trust4/human_TR.fa, refs/trust4/TRB_only.fa
# The reference files are not committed (refs/ is covered by .gitignore).
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
OUT="$ROOT/refs/data/trust4"
URL="https://www.imgt.org/download/GENE-DB/IMGTGENEDB-ReferenceSequences.fasta-nt-WithGaps-F+ORF+inframeP"
MODE="${1:-trb}"

mkdir -p "$OUT"

# [1/3] Download the IMGT GENEDB (all species, ~6.4 MB)
if [ -s "$OUT/IMGTGENEDB.fa" ]; then
    echo "[1/3] IMGTGENEDB.fa exists, skipping download"
else
    echo "[1/3] downloading IMGT GENEDB ..."
    curl -fsSL -o "$OUT/IMGTGENEDB.fa" "$URL"
fi

# [2/3] Extract exactly by species + strip gaps + stitch per gene
echo "[2/3] extracting human TCR genes and stripping gaps ..."
python3 - "$OUT/IMGTGENEDB.fa" "$OUT/human_TR.fa" <<'PY'
import sys

src, dst = sys.argv[1], sys.argv[2]
seqs = {}          # gene -> [seq fragments]
order = []
hdr, buf = None, []

def flush():
    if hdr is None:
        return
    cols = hdr.split('|')
    if len(cols) < 6:
        return
    gene, species = cols[1], cols[2]
    # keep humans only; the species name in the raw data is "Homo sapiens" (with a space)
    if species.strip() != 'Homo sapiens':
        return
    if not gene.startswith('TR'):
        return
    seq = ''.join(buf).replace('.', '').upper()
    if not seq:
        return
    if gene not in seqs:
        seqs[gene] = []
        order.append(gene)
    # multiple exons/fragments of the same gene are stitched in order of appearance
    seqs[gene].append(seq)

with open(src) as f:
    for line in f:
        line = line.rstrip('\n')
        if line.startswith('>'):
            flush()
            hdr, buf = line[1:], []
        else:
            buf.append(line.strip())
    flush()

with open(dst, 'w') as out:
    for g in order:
        out.write('>%s\n%s\n' % (g, ''.join(seqs[g])))

n_trb = sum(1 for g in order if g.startswith('TRB'))
print('  genes written: %d (TRB: %d)' % (len(order), n_trb))
PY

# [3/3] Optional: keep TRB only
if [ "$MODE" != "--all-tcr" ]; then
    echo "[3/3] generating TRB_only.fa ..."
    python3 - "$OUT/human_TR.fa" "$OUT/TRB_only.fa" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]
seqs, name = {}, None
for line in open(src):
    line = line.strip()
    if line.startswith('>'):
        name = line[1:]
        seqs[name] = []
    elif name:
        seqs[name].append(line)
trb = {k: ''.join(v) for k, v in seqs.items() if k.startswith('TRB')}
with open(dst, 'w') as out:
    for k in sorted(trb):
        out.write('>%s\n%s\n' % (k, trb[k]))
v = [len(s) for k, s in trb.items() if k.startswith('TRBV')]
print('  TRB genes: %d, mean TRBV length: %.0f bp (normally ~285)'
      % (len(trb), sum(v) / max(1, len(v))))
PY
else
    echo "[3/3] --all-tcr: keeping all of TRA/TRB/TRD/TRG"
fi

echo "[done] reference files are in $OUT"