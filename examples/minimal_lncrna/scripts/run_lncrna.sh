#!/usr/bin/env bash
# =============================================================================
# Minimal reproducible example: significant lncRNA -> non-canonical ORF -> coding filter -> 8-11mer peptides -> HLA-I binding
#
# Input layout matches examples/minimal_pseudogene:
#   data/lncRNA_DE.tsv         DESeq2 results for all 174 samples
#   data/lncRNA_sig_genes.txt  list of significant genes (100, stratified sample of Up 50 + Down 50)
#   data/lncRNA_sig.gtf        subset GTF for these 100 genes (685 transcripts)
#
# The only difference from examples/minimal_pseudogene is the **gene type**: there it is pseudogenes,
# here it is lncRNAs. Upstream also comes from the full DE over 174 samples; the downstream scripts, parameters and criteria are identical.
#
# Why 100 genes instead of all 9,863: a full run cuts out 5,185,827 peptides;
# 5.2 million lines cannot be shipped with the example, and NetMHCpan alone would take 1.5 hours. Taking 100 genes lets the upstream
# run in full for real (truncation is not applied to peptides, so the step proportions are genuine), while NetMHCpan drops to 9 minutes.
#
# External dependencies:
#   refs/data/genome/GRCh38.primary_assembly.genome.fa.gz   GRCh38 genome
#   refs/tools-restricted/netMHCpan-4.1/               NetMHCpan (licence-restricted)
#
# Usage:
#   ./scripts/run_lncrna.sh [--out DIR] [--skip-netmhcpan]
#   PEP_LIMIT=50000 ./scripts/run_lncrna.sh        # limit the number of peptides for a quick trial run
#
# Step parameters match those of the main pipeline docker/scripts/stage2b_orf_noncoding.sh:
#   ORFfinder -s 0 -ml 30    CPAT >=0.364 and CPC2=coding    NetMHCpan -BA -inptype 1
# =============================================================================
set -euo pipefail

EX_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
DOCKER_DIR="$(cd "$EX_DIR/../../docker" && pwd)"
DATA="$EX_DIR/data"
OUT="$EX_DIR/out"
EXPECTED="$EX_DIR/expected"
REF_DIR="${REF_DIR:-$DOCKER_DIR/refs}"
# refs/ splits into two parts: reference data and licence-restricted software, each of which can be overridden separately
DATA_DIR="${DATA_DIR:-$REF_DIR/data}"
RESTRICTED_DIR="${RESTRICTED_DIR:-$REF_DIR/tools-restricted}"
IMAGE="${IMAGE:-ncpeak/base:0.8}"
CPAT_CUTOFF="${CPAT_CUTOFF:-0.364}"
RANK_CUTOFF="${RANK_CUTOFF:-2}"
PEP_LENGTHS="${PEP_LENGTHS:-8,9,10,11}"
# NetMHCpan is pure Python and single-threaded: 2.6 million peptides x 7 alleles takes over two hours.
# Setting this to a non-zero value takes only the first N peptides (lexicographic order), for a quick end-to-end smoke test.
# Default 0 = no limit, consistent with the main pipeline.
PEP_LIMIT="${PEP_LIMIT:-0}"
SKIP_NMC=0
CHECK=0
UIDGID="$(id -u):$(id -g)"

while [ $# -gt 0 ]; do
  case "$1" in
    --out)      OUT="$2"; shift 2 ;;
    --out=*)    OUT="${1#*=}"; shift ;;
    --skip-netmhcpan) SKIP_NMC=1; shift ;;
    --check)    CHECK=1; shift ;;
    -h|--help)  sed -n '2,22p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

GENOME="$DATA_DIR/genome/GRCh38.primary_assembly.genome.fa.gz"
NMC="$RESTRICTED_DIR/netMHCpan-4.1/netMHCpan_run.sh"

[ -s "$GENOME" ] || {
  echo "[ERR] missing genome: $GENOME" >&2
  echo "      the genome is not committed (806 MB). Download the GRCh38 primary assembly, then either:" >&2
  echo "        a) put it at \$DATA_DIR/genome/GRCh38.primary_assembly.genome.fa.gz" >&2
  echo "        b) point at an existing directory with DATA_DIR=/path/to/refs/data ./scripts/run_lncrna.sh" >&2
  echo "      see the \"External dependencies\" section of README." >&2
  exit 1
}
[ -s "$DATA/lncRNA_sig.gtf" ] || { echo "[ERR] missing GTF: $DATA/lncRNA_sig.gtf" >&2; exit 1; }
if [ "$SKIP_NMC" = "0" ] && [ ! -x "$NMC" ]; then
  echo "[ERR] missing NetMHCpan: $NMC" >&2
  echo "      it is licence-restricted software that must be requested from the DTU website. Without a licence, add --skip-netmhcpan" >&2
  exit 1
fi

mkdir -p "$OUT"
echo "=== output directory: $OUT"

# =============================================================================
# 1. transcript sequences from the GTF
# =============================================================================
# Uses the same script as the main pipeline: splice by exon, reverse-complement on the
# strand, uniform 60-column wrapping.
# (gffread -w produces inconsistent line widths that make ORFfinder fail, so it is not used.)
echo "=== [1/6] extract transcript sequences ==="
docker run --rm -u "$UIDGID" \
  -v "$DATA:/d:ro" -v "$DATA_DIR:/refs/data:ro" -v "$DOCKER_DIR/scripts:/s:ro" -v "$OUT:/o" \
  --entrypoint bash "$IMAGE" -c "
export PATH=/opt/conda/envs/py3/bin:\$PATH
python3 /s/extract_transcripts.py /refs/data/genome/GRCh38.primary_assembly.genome.fa.gz \
        /d/lncRNA_sig.gtf --all /o/input.fasta 0" | sed 's/^/  /'
N_TX=$(grep -c '^>' "$OUT/input.fasta")
echo "  transcripts: $N_TX"

# =============================================================================
# 2. ORFfinder
# =============================================================================
# -s 0: search both strands; -ml 30: minimum 30 nt, to avoid fragmented short ORFs.
echo "=== [2/6] ORFfinder (-s 0 -ml 30) ==="
docker run --rm -u "$UIDGID" -v "$OUT:/o" --entrypoint bash "$IMAGE" -c '
set -e
export PATH=/opt/conda/envs/py3/bin:/opt/bio:$PATH
cd /o
mkdir -p orf
ORFfinder -in input.fasta -s 0 -ml 30 -out orf/orf_nt.fasta      -outfmt 1 >/dev/null 2>&1
ORFfinder -in input.fasta -s 0 -ml 30 -out orf/orf_protein.fasta -outfmt 0 >/dev/null 2>&1
echo -n "  ORF: "; grep -c "^>" orf/orf_protein.fasta'

# =============================================================================
# 3-4. CPAT + CPC2
# =============================================================================
echo "=== [3/6] CPAT coding potential ==="
docker run --rm -u "$UIDGID" -v "$OUT:/o" --entrypoint bash "$IMAGE" -c "
set -e
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /o
mkdir -p cpat
cpat_run -g input.fasta -d /opt/software/CPAT/Human_logitModel.RData \
         -x /opt/software/CPAT/Human_Hexamer.tsv -o cpat/cpat_out >/dev/null 2>&1
echo -n '  CPAT rows: '; grep -vc '^#' cpat/cpat_out.ORF_prob.best.tsv"

echo "=== [4/6] CPC2 coding potential ==="
docker run --rm -u "$UIDGID" -v "$OUT:/o" --entrypoint bash "$IMAGE" -c "
set -e
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /o
mkdir -p cpc2
python /opt/software/CPC2-bin/CPC2.py -i input.fasta -o cpc2/cpc2_out >/dev/null 2>&1
echo -n '  CPC2 rows: '; grep -vc '^#' cpc2/cpc2_out"

# =============================================================================
# 5. coding filter (CPAT ∩ CPC2)
# =============================================================================
echo "=== [5/6] coding filter (CPAT >= $CPAT_CUTOFF and CPC2 = coding) ==="
docker run --rm -u "$UIDGID" -v "$OUT:/o" -v "$DOCKER_DIR/scripts:/s:ro" \
  --entrypoint bash "$IMAGE" -c "
export PATH=/opt/conda/envs/py3/bin:\$PATH
python3 /s/coding_filter.py /o $CPAT_CUTOFF" | sed 's/^/  /'
N_CODING=$(wc -l < "$OUT/coding/coding_ids.txt")
N_ORF=$(grep -c '^>' "$OUT/coding/coding_orf_protein.fasta")
echo "  coding transcripts: $N_CODING / coding ORF proteins: $N_ORF"

# =============================================================================
# 6. cut 8-11mer candidate peptides
# =============================================================================
echo "=== [6/6] cut 8-11mer candidate peptides ==="
python3 - "$OUT" "$PEP_LIMIT" <<'PY'
import sys, os
out, limit = sys.argv[1], int(sys.argv[2] or 0)
seqs, name, buf = {}, None, []
with open(os.path.join(out, "coding", "coding_orf_protein.fasta")) as fh:
    for line in fh:
        line = line.strip()
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf)
            name, buf = line[1:], []
        elif line:
            buf.append(line)
if name:
    seqs[name] = "".join(buf)
peps = set()
for s in seqs.values():
    for k in (8, 9, 10, 11):
        for i in range(len(s) - k + 1):
            m = s[i:i + k]
            if "*" not in m:
                peps.add(m)
ordered = sorted(peps)
total = len(ordered)
if limit and limit < total:
    ordered = ordered[:limit]
with open(os.path.join(out, "peptides.txt"), "w") as fh:
    fh.write("\n".join(ordered) + "\n")
note = f" (PEP_LIMIT truncated from {total:,})" if len(ordered) < total else ""
print(f"  ORF {len(seqs)} -> unique peptides {len(ordered):,}{note}")
PY

# =============================================================================
# 7. NetMHCpan (optional)
# =============================================================================
BOUND=0
if [ "$SKIP_NMC" = "1" ]; then
  echo "=== [skipped] NetMHCpan (--skip-netmhcpan) ==="
  echo "  candidate peptides generated: $OUT/peptides.txt"
  echo "  expected binding results: $EX_DIR/expected/bound_peptides.tsv"
else
  echo "=== [7/7] NetMHCpan-4.1 binding prediction (EL_Rank < $RANK_CUTOFF) ==="
  # Use the alleles from HLA typing; 3 of them are absent from NetMHCpan's hla_pseudo list (A11303/B07386/B40421),
  # the main pipeline skips them as failures too, so they are excluded outright here.
  ALLELE_ALL="$OUT/alleles.txt"
  if [ -s "$DOCKER_DIR/work/result/stage3/hla/alleles.txt" ]; then
    grep -vE 'HLA-A11303|HLA-B07386|HLA-B40421' \
      "$DOCKER_DIR/work/result/stage3/hla/alleles.txt" > "$ALLELE_ALL"
  else
    printf '%s\n' HLA-A0301 HLA-A1110 HLA-A3101 HLA-B0705 HLA-B3802 HLA-C0702 HLA-C1505 > "$ALLELE_ALL"
  fi
  mkdir -p "$OUT/binding"
  # NetMHCpan itself is **single-threaded** (measured 99.9% on one core, NLWP=1), so running the 7 alleles serially
  # would take 7 full runtimes. But alleles are independent of each other and share no state, so they are run in parallel.
  # One allele takes about 7 min @ 78k peptides; 7 in parallel still about 7 min wall-clock.
  # On machines with too few cores, limit concurrency with JOBS (e.g. when other jobs are running on the machine).
  JOBS="${JOBS:-$(nproc)}"
  echo "  parallelism: $JOBS ($(wc -l < "$ALLELE_ALL") alleles)"
  # -inptype 1 is PEPTIDE mode: it predicts only the peptides in the list itself.
  # The default FASTA mode would cut each peptide into all of its substrings, inflating the run more than tenfold for nothing.
  pids=(); names=()
  while read -r al; do
    [ -n "$al" ] || continue
    # throttling: once the number of jobs already running reaches JOBS, wait for the earliest one to finish
    while [ "$(jobs -rp | wc -l)" -ge "$JOBS" ]; do wait -n 2>/dev/null || break; done
    docker run --rm -u "$UIDGID" \
      -v "$RESTRICTED_DIR/netMHCpan-4.1:/opt/netMHCpan-4.1:ro" -v "$OUT:/o" \
      --entrypoint bash "$IMAGE" \
      -c "/opt/netMHCpan-4.1/netMHCpan_run.sh -a $al -f /o/peptides.txt \
          -l $PEP_LENGTHS -BA -inptype 1 > /o/binding/$al.txt 2>&1" \
      &
    pids+=($!); names+=("$al")
  done < "$ALLELE_ALL"
  for i in "${!pids[@]}"; do
    if wait "${pids[$i]}"; then
      echo "  ${names[$i]} done"
    else
      echo "  [warn] prediction failed for ${names[$i]} (see out/binding/${names[$i]}.txt)"
    fi
  done

  # Field positions on data rows (NetMHCpan 4.1b, 16 segments per data row):
  #   1 Pos | 2 MHC | 3 Peptide | 4 Core | 5-9 Of/Gp/Gl/Ip/Il | 10 Icore
  #   11 Identity | 12 Score_EL | 13 %Rank_EL | 14 Score_BA | 15 %Rank_BA | 16 Aff(nM)
  # The BindLevel column is empty on most rows and disappears when collapsed, which changes
  # the field count, so %Rank_EL is taken from **absolute position 13**,
  # never from a reverse index such as NF-4 (the header has 17 columns but data rows have 16).
  awk -v c="$RANK_CUTOFF" '
      $11 == "PEPLIST" && $1 ~ /^[0-9]+$/ && $13 + 0 < c {
        printf "%s\t%s\t%s\t%s\t%s\n", $3, $2, $13, $12, $16
      }
    ' "$OUT"/binding/*.txt | sort -u > "$OUT/bound_peptides.tsv"
  {
    printf "peptide\tallele\trank_el\tscore_el\taff_nM\n"
    cat "$OUT/bound_peptides.tsv"
  } > "$OUT/bound_peptides.tmp" && mv "$OUT/bound_peptides.tmp" "$OUT/bound_peptides.tsv"

  BOUND=$(($(wc -l < "$OUT/bound_peptides.tsv") - 1))
  BOUND_UNIQ=$(awk 'NR>1{print $1}' "$OUT/bound_peptides.tsv" | sort -u | wc -l)
  echo "  binding pairs (peptide x allele, EL_Rank < $RANK_CUTOFF): $BOUND / unique peptides: $BOUND_UNIQ"
fi

# =============================================================================
# summary
# =============================================================================
{
  echo "step	value"
  echo "transcripts	$N_TX"
  echo "orfs	$(grep -c '^>' "$OUT/orf/orf_protein.fasta")"
  echo "cpat_coding	$(awk -F'\t' -v c="$CPAT_CUTOFF" 'NR>1 && $NF+0>=c' "$OUT/cpat/cpat_out.ORF_prob.best.tsv" | wc -l)"
  echo "cpc2_coding	$(awk -F'\t' '$NF=="coding"' "$OUT/cpc2/cpc2_out" | wc -l)"
  echo "coding_transcripts	$N_CODING"
  echo "coding_orfs	$N_ORF"
  echo "peptides	$(wc -l < "$OUT/peptides.txt")"
  if [ "$SKIP_NMC" = "1" ]; then
    echo "bound_pairs	skipped"
    echo "bound_unique_peptides	skipped"
  else
    echo "bound_pairs	$BOUND"
    echo "bound_unique_peptides	$BOUND_UNIQ"
  fi
} > "$OUT/summary.txt"
echo
echo "=== done, summary:"
column -t "$OUT/summary.txt"

if [ "$CHECK" = "1" ]; then
  echo
  echo "=== comparison against expected/ ==="
  rc=0
  # small files are compared byte for byte
  for f in summary.txt bound_peptides.tsv; do
    [ -s "$EXPECTED/$f" ] || continue      # no bound_peptides.tsv with --skip-netmhcpan
    printf '  %-22s ' "$f"
    if cmp -s "$OUT/$f" "$EXPECTED/$f"; then echo "match"; else echo "differ"; rc=1; fi
  done
  # large files (input.fasta 2.8 MB, peptides.txt 27 MB) are not committed and are verified by SHA256.
  # An identical hash is equivalent to byte-for-byte identity, and the repository saves 27 MB.
  if [ -s "$EXPECTED/SHA256SUMS" ]; then
    while read -r want nlines f; do
      case "$want" in \#*|"") continue ;; esac
      printf '  %-22s ' "$f"
      if [ ! -s "$OUT/$f" ]; then
        echo "missing"; rc=1; continue
      fi
      got=$(sha256sum "$OUT/$f" | awk '{print $1}')
      if [ "$got" = "$want" ]; then
        echo "match ($nlines lines)"
      else
        # the most common deviation is PEP_LIMIT truncation, flagged separately
        act=$(wc -l < "$OUT/$f")
        if [ "$act" != "$nlines" ]; then
          echo "differ (line count $act != $nlines${PEP_LIMIT:+, possibly affected by PEP_LIMIT=$PEP_LIMIT})"
        else
          echo "differ (same line count but different content)"
        fi
        rc=1
      fi
    done < "$EXPECTED/SHA256SUMS"
  fi
  exit $rc
fi

echo
echo "Compare against expected/summary.txt to confirm the results match (or add --check to compare automatically)."