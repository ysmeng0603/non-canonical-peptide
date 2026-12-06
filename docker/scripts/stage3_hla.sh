#!/usr/bin/env bash
# stage3_hla: HLA-I typing + binding prediction
#
# Mirrors the upstream `scripts/03_HLA_I_binding_prediction/`:
#   1. arcasHLA: extract chr6 reads from stage1 BAMs -> typing (174 of 180 samples succeeded in the paper)
#   2. NetMHCpan-4.1: predict binding for stage2 peptide sequences, EL rank <0.5% strong binder / <2% weak binder
#
# Inputs:
#   work/result/stage1/bam/<SRR>.bam          (arcasHLA input)
#   work/result/stage2/as_jcast/<CMP>/psq_T*.fasta(NetMHCpan input; the paper only uses T1/T2)
# Outputs (work/result/stage3/):
#   hla/<SRR>.genotype.json    per-sample HLA-I typing
#   binding/<CMP>/<allele>.xls NetMHCpan results
#   summary.json
#
# Usage:
#   ./stage3_hla.sh --genotype-only   # typing only
#   ./stage3_hla.sh --binding-only    # binding prediction only (requires existing typing)
#   ./stage3_hla.sh                   # do both
#
# Prerequisites: refs/tools-restricted/arcasHLA/{dat_IMGTHLA,dat_ref}  produced by scripts/setup_arcashla_ref.sh
#       refs/tools-restricted/netMHCpan-4.1/                  unpacked + netMHCpan_run.sh
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
DATA_DIR="${DATA_ROOT:-$DOCKER_DIR/data}"
WORK_DIR="${WORK_ROOT:-$DOCKER_DIR/work}"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
RESTRICTED_DIR="${RESTRICTED_DIR:-$REF_DIR/tools-restricted}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
THREADS="${THREADS:-8}"

# The paper only looks at T1/T2 (T4 is an extra upstream output and is not used for HLA prediction)
PSQ_PATTERN="${PSQ_PATTERN:-psq_T1.fasta psq_T2.fasta}"
# peptide length range (NetMHCpan supports 8-11)
PEP_LENGTHS="${PEP_LENGTHS:-8,9,10,11}"
# binding prediction granularity: group = by genotype equivalence class (default, see the body); sample = strict per-sample
BIND_MODE="${BIND_MODE:-group}"
# peptide FASTA template per sample when BIND_MODE=sample; the placeholders {compare} and {sample} are available
FASTA_TEMPLATE="${FASTA_TEMPLATE:-}"

MODE="all"
case "${1:-}" in
  --genotype-only) MODE="geno" ;;
  --binding-only)  MODE="bind" ;;
esac

LOG_DIR="$WORK_DIR/build-logs"
OUT_DIR="$WORK_DIR/result/stage3"
mkdir -p "$LOG_DIR" "$OUT_DIR/hla" "$OUT_DIR/binding"

BAM_DIR="$WORK_DIR/result/stage1/bam"
STAGE2_DIR="$WORK_DIR/result/stage2/as_jcast"
AR=("$REF_DIR/models/arcasHLA/dat_IMGTHLA:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/IMGTHLA:ro"
    "$REF_DIR/models/arcasHLA/dat_ref:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/ref")

run() {  # run <logname> <cmd>
  local log="$LOG_DIR/stage3_$1.log"; shift
  echo "[$(date '+%H:%M:%S')] $*" | tee -a "$log"
  docker run --rm \
    -v "${AR[0]}" -v "${AR[1]}" \
    -v "$RESTRICTED_DIR/netMHCpan-4.1:/opt/netMHCpan-4.1:ro" \
    -v "$BAM_DIR:/bam:ro" \
    -v "$DATA_DIR/extra_data:$DATA_DIR/extra_data:ro" \
    -v "$STAGE2_DIR:/stage2:ro" \
    -v "$OUT_DIR:/out" \
    -v "$DOCKER_DIR/scripts:/work/scripts:ro" \
    "$IMAGE" bash -c "$*" >> "$log" 2>&1
}

# --- preflight checks --------------------------------------------------------
[ -d "$REF_DIR/models/arcasHLA/dat_ref" ] || { echo "[ERR] missing arcasHLA reference: $REF_DIR/models/arcasHLA/dat_ref"; echo "      run ./scripts/setup_arcashla_ref.sh first"; exit 1; }
[ -x "$RESTRICTED_DIR/netMHCpan-4.1/netMHCpan_run.sh" ] || { echo "[ERR] missing NetMHCpan: $RESTRICTED_DIR/netMHCpan-4.1"; exit 1; }

# --- 1. HLA typing (arcasHLA)-------------------------------------------------
if [ "$MODE" != "bind" ]; then
  echo "=== [1/2] arcasHLA typing ==="
  SHOWN=0
  for bam in "$BAM_DIR"/*.bam; do
    [ -s "$bam" ] || continue
    SRR=$(basename "$bam" .bam)
    # Note: a failed arcasHLA typing may still leave '{}' behind (2 bytes, so -s is true).
    # Checking only "file non-empty" would skip failed samples forever and also miscount them as
    # successful. We must confirm there are actually alleles in it before calling it done.
    if [ -s "$OUT_DIR/hla/$SRR.genotype.json" ] && \
       python3 -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d else 1)" \
               "$OUT_DIR/hla/$SRR.genotype.json" 2>/dev/null; then
      echo "  [$SRR] already typed, skipping"; SHOWN=$((SHOWN+1)); continue
    fi
    # Delete an empty {} left by a previous run, otherwise the success check below is fooled by it
    [ -s "$OUT_DIR/hla/$SRR.genotype.json" ] && rm -f "$OUT_DIR/hla/$SRR.genotype.json"
    # extract and genotype are two separate calls; intermediate files go to /tmp (inside the container)
    # so the output directory stays clean
    echo "  [$SRR] extracting chr6 reads and typing"
    run "arcas_$SRR" "set -euo pipefail
export PATH=/opt/conda/envs/py3/bin:\$PATH
cd /tmp
arcasHLA extract /bam/$SRR.bam -t $THREADS -o /tmp
arcasHLA genotype /tmp/$SRR.extracted.1.fq.gz /tmp/$SRR.extracted.2.fq.gz \
          -g A,B,C -t $THREADS -o /tmp
cp /tmp/$SRR.genotype.json /out/hla/
echo '--- typing ---'; cat /out/hla/$SRR.genotype.json"
    if [ -s "$OUT_DIR/hla/$SRR.genotype.json" ] && \
       python3 -c "import json,sys; d=json.load(open(sys.argv[1])); sys.exit(0 if d else 1)" \
               "$OUT_DIR/hla/$SRR.genotype.json" 2>/dev/null; then
      echo "  [$SRR] $(cat "$OUT_DIR/hla/$SRR.genotype.json")"
      SHOWN=$((SHOWN+1))
    else
      echo "  [warn] [$SRR] typing failed (insufficient HLA reads), see $LOG_DIR/stage3_arcas_$SRR.log"
      rm -f "$OUT_DIR/hla/$SRR.genotype.json"
    fi
  done
  echo "  successfully typed $SHOWN sample(s)"
  [ "$MODE" = "geno" ] && exit 0
fi

# --- 2. NetMHCpan binding prediction (by genotype equivalence class = the paper's per-sample basis)---------
# Upstream runs NetMHCpan "each sample with its own typing + its own peptide FASTA"
# (pseudogenes_netMHCpan.R generates a FASTA per SRR, then joins with HLA_1.txt).
# In this project the JCAST peptides are aggregated per comparison group (HC_vs_RA), so there is no
# per-sample peptide table; but **samples with the same genotype have the same allele set and give
# exactly the same predictions**, so we group by genotype equivalence class and run once per group,
# which is equivalent to the per-sample results of samples sharing a genotype.
# If a per-sample peptide table becomes available later, BIND_MODE=sample + FASTA_TEMPLATE switches
# to the strict basis.
echo "=== [2/2] NetMHCpan-4.1 binding prediction (mode: ${BIND_MODE})==="

# Typing equivalence classes + task table are both generated inside the container (stage3_tasks.py is mounted at /work/scripts)
if [ "$BIND_MODE" = "sample" ]; then
  [ -n "${FASTA_TEMPLATE:-}" ] || { echo "[ERR] BIND_MODE=sample requires FASTA_TEMPLATE"; exit 1; }
  run tasks "set -euo pipefail
python3 /work/scripts/stage3_tasks.py groups --hla-dir /out/hla --out /out/hla/genotype_groups.tsv
python3 /work/scripts/stage3_tasks.py tasks --mode sample \
  --stage2-dir /stage2 --psq '$PSQ_PATTERN' --hla-dir /out/hla \
  --fasta-template '$FASTA_TEMPLATE' --task-out /out/binding/task.tsv"
else
  run tasks "set -euo pipefail
python3 /work/scripts/stage3_tasks.py groups --hla-dir /out/hla --out /out/hla/genotype_groups.tsv
python3 /work/scripts/stage3_tasks.py tasks --mode group \
  --stage2-dir /stage2 --psq '$PSQ_PATTERN' \
  --groups /out/hla/genotype_groups.tsv --task-out /out/binding/task.tsv"
fi
grep -E 'equivalence classes|task entries|alleles|typing|empty typing|\]' "$LOG_DIR/stage3_tasks.log" | tail -8
[ -s "$OUT_DIR/binding/task.tsv" ] || { echo "[ERR] task table is empty, see $LOG_DIR/stage3_tasks.log"; exit 1; }

# Run NetMHCpan one task at a time: -BA computes both %Rank_EL and %Rank_BA (the paper judges binding strength by EL rank)
# Note: for this version of NetMHCpan, -xls/-xlsfile was measured to produce 0-byte files; stdout holds the complete results.
run netmhcpan "set -euo pipefail
export TMPDIR=/tmp/nmcp
mkdir -p \$TMPDIR
tail -n +2 /out/binding/task.tsv | while IFS=\$'\t' read -r tag fasta allele n_al detail; do
  [ -n \"\$tag\" ] || continue
  outdir=/out/binding/\$tag
  mkdir -p \$outdir
  outf=\$outdir/\${allele}.txt
  if [ -s \"\$outf\" ]; then continue; fi
  # Note: NetMHCpan 4.1b writes errors (such as \"cannot be found in hla_pseudo list\")
  #   to **stdout**, not stderr (measured: stderr is always 0 bytes).
  #   So here we write stdout to a temp file only, rename it on success and keep it as .err on failure.
  tmpf=\$outdir/\${allele}.tmp
  if /opt/netMHCpan-4.1/netMHCpan_run.sh -a \"\$allele\" -f \"\$fasta\" \
       -l $PEP_LENGTHS -BA > \"\$tmpf\" 2>&1; then
    mv \"\$tmpf\" \"\$outf\"
  else
    mv \"\$tmpf\" \$outdir/\${allele}.err
  fi
done
echo -n 'prediction units: '; ls -d /out/binding/*/ 2>/dev/null | grep -v '^/out/binding/\$' | wc -l
echo -n 'result files: '; find /out/binding -name '*.txt' | wc -l
echo -n 'failed: '; find /out/binding -name '*.err' | wc -l"
[ -n "$(find "$OUT_DIR/binding" -name '*.txt' 2>/dev/null | head -1)" ] || { echo "[ERR] NetMHCpan produced nothing, see $LOG_DIR/stage3_netmhcpan.log"; exit 1; }

# --- 2b. Parse the NetMHCpan text output -> TSV ------------------------------
echo "=== [2b] parsing NetMHCpan results ==="
run parse "set -euo pipefail
python3 /work/scripts/parse_netmhcpan.py /out/binding"
# --- 3. Summary --------------------------------------------------------------
echo "=== summary ==="
python3 - "$OUT_DIR" <<'PY2'
import json, os, sys, glob, csv
root = sys.argv[1]
geno = {os.path.basename(f).replace(".genotype.json", ""): json.load(open(f))
        for f in glob.glob(os.path.join(root, "hla", "*.genotype.json"))}
untyped = sorted(k for k, v in geno.items() if not any(v.values()))
typed = sorted(k for k in geno if k not in untyped)

groups = {}
gp = os.path.join(root, "hla", "genotype_groups.tsv")
if os.path.exists(gp):
    with open(gp) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            groups.setdefault(row["group"], {"samples": row["group_samples"].split(","),
                                             "alleles": row["alleles"].split(",")})

bind = {}
for d in sorted(glob.glob(os.path.join(root, "binding", "*"))):
    if not os.path.isdir(d):
        continue
    unit = os.path.basename(d)
    tsv = os.path.join(d, "%s_binding.tsv" % unit)
    rec = {"allele_files": len([f for f in glob.glob(os.path.join(d, "*.txt"))]),
           "failed_alleles": []}
    fa = os.path.join(d, "skipped_alleles.txt")
    if os.path.exists(fa):
        rec["failed_alleles"] = [l.strip() for l in open(fa) if l.strip()]
    if os.path.exists(tsv):
        with open(tsv) as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        rec["predictions"] = len(rows)
        rec["unique_peptides"] = len({r["peptide"] for r in rows})
        rec["strong"] = sum(1 for r in rows if r["bind_level"] == "Strong")
        rec["weak"] = sum(1 for r in rows if r["bind_level"] == "Weak")
        rec["bound_peptides"] = len({r["peptide"] for r in rows if r["bind_level"] != "None"})
    else:
        rec["predictions"] = 0
    bind[unit] = rec

out = {"genotype": {"typed": typed, "untyped": untyped, "n_typed": len(typed),
                    "n_untyped": len(untyped)},
       "genotype_groups": groups,
       "binding_mode": os.environ.get("BIND_MODE", "group"),
       "binding": bind,
       "paper_anchor": {"HLA_typed_samples": "174/180",
                        "note": "paper: 180 samples; this project: 5 samples, 3 typed successfully"}}
p = os.path.join(root, "summary.json")
json.dump(out, open(p, "w"), indent=2, ensure_ascii=False)
print("writing", p)
print("  typed %d/%d samples: %s" % (len(typed), len(geno), ", ".join(typed)))
if untyped:
    print("  empty typing (chr6 coverage too low): %s" % ", ".join(untyped))
tot = 0
for k, v in sorted(bind.items()):
    tot += v["predictions"]
    print("  %-46s %6d rows, %5d unique peptides, %5d binders (strong %d / weak %d)%s"
          % (k, v["predictions"], v.get("unique_peptides", 0), v.get("bound_peptides", 0),
             v.get("strong", 0), v.get("weak", 0),
             (", %d alleles failed" % len(v["failed_alleles"])) if v["failed_alleles"] else ""))
print("  total prediction rows: %d" % tot)
PY2
echo "=== stage3 done ==="