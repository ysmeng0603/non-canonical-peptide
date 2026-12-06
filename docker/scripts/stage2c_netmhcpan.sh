#!/usr/bin/env bash
# stage2c step 9: run NetMHCpan-4.1 on the circRNA candidate peptides and keep only
# the binding peptides.
#
# Why this step exists:
#   stage5_pmt.sh assumes the incoming candidate peptides have already passed the
#   "HLA binding" gate (the paper's definition: EL_Rank < 2). The AS / lncRNA branches
#   handle this in stage3, but stage3_tasks.py scans the <comparison>/<unit>/psq_T*.fasta
#   directory layout, whereas the circRNA branch produces a single candidates.tsv, which
#   cannot be plugged in. So this step is added separately before stage5.
#
# Usage
#   ./scripts/stage2c_netmhcpan.sh [-c candidates.tsv] [-r rank_cutoff] [-o outdir]
#
# Output (default work/result/stage2/circRNA/binding/)
#   peptides.txt          peptides sent for prediction (deduplicated, one per line)
#   alleles.txt           allele list (in candidate-table notation, HLA-A*03:01)
#   alleles_nmc.txt       same, in NetMHCpan notation (HLA-A0301)
#   <allele>.txt          raw NetMHCpan output (one per allele; failures keep a .err file)
#   binding.tsv           summary: peptide, allele, len, score_EL, rank_EL
#   bound_candidates.tsv  table passing the threshold (two columns, peptide + allele, can be
#                         passed straight to stage5)
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
WORK_DIR="${WORK_DIR:-$DOCKER_DIR/work}"
REF_DIR="${REF_DIR:-$DOCKER_DIR/refs}"
RESTRICTED_DIR="${RESTRICTED_DIR:-$REF_DIR/tools-restricted}"
LOG_DIR="$WORK_DIR/build-logs"
IMAGE="${IMAGE:-ncpeak/base:0.7}"
PEP_LENGTHS="${PEP_LENGTHS:-8,9,10,11}"
RANK_CUTOFF="${RANK_CUTOFF:-2}"          # paper's definition: EL_Rank < 2
CAND_TSV=""
OUT=""

while getopts "c:r:o:h" opt; do
  case "$opt" in
    c) CAND_TSV="$OPTARG" ;;
    r) RANK_CUTOFF="$OPTARG" ;;
    o) OUT="$OPTARG" ;;
    h) sed -n '2,21p' "$0"; exit 0 ;;
    *) exit 2 ;;
  esac
done

[ -n "$CAND_TSV" ] || CAND_TSV="$WORK_DIR/result/stage2/circRNA/candidates.tsv"
[ -f "$CAND_TSV" ] || { echo "[ERR] cannot find $CAND_TSV"; exit 1; }
[ -n "$OUT" ] || OUT="$WORK_DIR/result/stage2/circRNA/binding"
[ -x "$RESTRICTED_DIR/netMHCpan-4.1/netMHCpan_run.sh" ] || {
  echo "[ERR] missing NetMHCpan: $RESTRICTED_DIR/netMHCpan-4.1/netMHCpan_run.sh"; exit 1; }
mkdir -p "$OUT" "$LOG_DIR"

# Directory holding the candidate table (inside the container: path relative to $WORK_DIR)
CAND_DIR="$(dirname "$CAND_TSV")"
REL_DIR="$(realpath --relative-to="$WORK_DIR" "$CAND_DIR")"
REL_CAND="$(realpath --relative-to="$WORK_DIR" "$CAND_TSV")"

run() {
  local name="$1" cmd="$2"
  echo "[$(date '+%H:%M:%S')] $name"
  docker run --rm \
    -v "$RESTRICTED_DIR/netMHCpan-4.1:/opt/netMHCpan-4.1:ro" \
    -v "$WORK_DIR:/work" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    "$IMAGE" bash -c "cd /work/$REL_DIR && $cmd"
}

echo "=== [9/9] NetMHCpan binding prediction (EL_Rank < $RANK_CUTOFF, -l $PEP_LENGTHS) ==="
echo "  candidate table: $REL_CAND"

# --- 1. Prepare the FASTA-free peptide and allele lists ----------------------
run prep "set -euo pipefail
mkdir -p binding
awk -F'\t' 'NR>1 {print \$1}' /work/$REL_CAND | sort -u > binding/peptides.txt
awk -F'\t' 'NR>1 {print \$2}' /work/$REL_CAND | sort -u > binding/alleles.txt
# NetMHCpan expects the HLA-A0301 style: drop * and :, keeping only the first two fields.
# Passing A*03:01 directly makes it report that it cannot be found in the hla_pseudo list.
python3 /work/scripts/nmc_allele_name.py binding/alleles.txt binding/alleles_nmc.txt
echo \"  peptides: \$(wc -l < binding/peptides.txt), alleles: \$(wc -l < binding/alleles.txt)\""

# --- 2. One prediction per allele -------------------------------------------
# Use -inptype 1 (PEPTIDE mode): the input is a list of one peptide per line, not a FASTA.
#
# This is critical. The default FASTA mode **splits each input peptide into all its 8-11 mer
# substrings again** and predicts them as well (34,551 peptides would balloon to about
# 44 thousand, including 10 thousand non-candidate substrings), which takes 27 minutes per
# allele. With PEPTIDE mode only the input peptides themselves are predicted: measured at
# 19 seconds for 5,000 peptides, and about 2 minutes per allele for the full 34,551.
#
# Reuses the external netMHCpan_run.sh (the same wrapper as stage3).
# Note: NetMHCpan 4.1b writes its errors (e.g. an allele missing from the hla_pseudo list)
#   to **stdout** rather than stderr, so we only write a temporary file, rename it on
#   success, and keep a .err file on failure.
run mhc "set -euo pipefail
outdir=\$(pwd)/binding
ok=0; fail=0; skip=0
while read -r al; do
  [ -n \"\$al\" ] || continue
  outf=\"\$outdir/\$al.txt\"
  if [ -s \"\$outf\" ]; then skip=\$((skip+1)); continue; fi
  tmpf=\"\$outdir/\$al.tmp\"
  if /opt/netMHCpan-4.1/netMHCpan_run.sh -a \"\$al\" -f \"\$outdir/peptides.txt\" \
       -l $PEP_LENGTHS -BA -inptype 1 > \"\$tmpf\" 2>&1; then
    mv \"\$tmpf\" \"\$outf\"; ok=\$((ok+1))
  else
    mv \"\$tmpf\" \"\$outdir/\$al.err\"; fail=\$((fail+1))
    echo \"  [warn] prediction failed for \$al, see binding/\$al.err\"
  fi
done < \"\$outdir/alleles_nmc.txt\"
echo \"  \$ok succeeded, \$skip already present, \$fail failed\""

# --- 3. Compile -------------------------------------------------------------
# NetMHCpan data row fields (1-based):
#   1 Pos  2 MHC  3 Peptide  4 Core  5 Of  6 Gp  7 Gl  8 Ip  9 Il
#   10 Icore  11 Identity  12 Score_EL  13 %Rank_EL  ... 15 Score_BA ...
run collect "set -euo pipefail
python3 - <<'PY'
import glob, os, re
files = sorted(glob.glob('binding/*.txt'))
best, n_raw = {}, 0
# The file name uses NetMHCpan notation (HLA-A0301); map it back to the notation used in
# the candidate table (HLA-A*03:01)
maps = {}
for line in open('binding/alleles.txt'):
    orig = line.strip()
    m = re.match(r'^(?:HLA-)?([ABC])\*(\d+):(\d+)', orig)
    if m:
        maps['HLA-%s%s%s' % (m.group(1), m.group(2), m.group(3))] = orig
for p in files:
    nm = os.path.basename(p)[:-4]
    al = maps.get(nm, nm)
    for line in open(p, errors='replace'):
        f = line.split()
        # The first field of a data row is the position within the peptide (an integer);
        # header and comment rows are not
        if len(f) < 14 or not f[0].isdigit():
            continue
        pep = f[2]
        try:
            score_el = float(f[11]); rank_el = float(f[12])
        except (IndexError, ValueError):
            continue
        n_raw += 1
        # -BA makes the same peptide appear once in each of the EL/BA sections; deduplicate
        # by (peptide, allele) and keep the smallest rank
        key = (pep, al)
        if key not in best or rank_el < best[key][1]:
            best[key] = (score_el, rank_el)
with open('binding/binding.tsv', 'w') as fh:
    fh.write('peptide\tallele\tlen\tscore_EL\trank_EL\n')
    for (pep, al), (sc, rk) in sorted(best.items()):
        fh.write('%s\t%s\t%d\t%.5f\t%.4f\n' % (pep, al, len(pep), sc, rk))
print('  %d allele files, %d predicted rows, %d (peptide, allele) pairs after deduplication'
      % (len(files), n_raw, len(best)))
PY"

# --- 4. Keep only EL_Rank < cutoff ------------------------------------------
run filter "set -euo pipefail
python3 - <<'PY'
cut = $RANK_CUTOFF
# Only accept the peptides we actually submitted. NetMHCpan's -l 8,9,10,11 splits each input
# peptide into all its 8-11 mer substrings and predicts them as well; the extra substring
# peptides are not part of the candidate set and must be filtered out.
keep = {l.strip() for l in open('binding/peptides.txt') if l.strip()}
pairs = set()
n_dropped = 0
with open('binding/binding.tsv') as fh:
    fh.readline()
    for line in fh:
        f = line.rstrip('\n').split('\t')
        if len(f) < 5:
            continue
        if f[0] not in keep:
            n_dropped += 1
            continue
        try:
            if float(f[4]) < cut:
                pairs.add((f[0], f[1]))
        except ValueError:
            continue
pairs = sorted(pairs)
with open('binding/bound_candidates.tsv', 'w') as fh:
    fh.write('peptide\tallele\n')
    for p, a in pairs:
        fh.write('%s\t%s\n' % (p, a))
print('  %d non-input substring peptides excluded' % n_dropped)
print('  binding peptide pairs (peptide x allele): %d' % len(pairs))
print('  peptides involved: %d' % len({p for p, _ in pairs}))
PY"

echo "=== done, output in $OUT ==="
ls -lh "$OUT"/binding.tsv "$OUT"/bound_candidates.tsv 2>/dev/null || true