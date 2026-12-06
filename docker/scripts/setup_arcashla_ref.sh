#!/usr/bin/env bash
# Build the arcasHLA reference data (IMGTHLA + prebuilt index)
#
# Background (pitfall hit on 2026-11-15):
#   The bioconda arcas-hla package does **not** ship dat/IMGTHLA, nor the dat/ref index;
#   running `arcasHLA reference` directly fails with
#   FileNotFoundError: .../wmda/hla_nom_p.txt.
#   `arcasHLA reference` (no arguments) skips the build when hla.dat already exists;
#   `--rebuild` is required to generate dat/ref.
#
# Outputs (committed to the refs volume, mounted read-only at run time):
#   refs/tools-restricted/arcasHLA/dat_IMGTHLA/{hla.dat, wmda/}
#   refs/tools-restricted/arcasHLA/dat_ref/{hla.fasta, hla.idx, hla.p.json, ...}
set -euo pipefail

DOCKER_DIR="$(cd "$(dirname "$0")/.." && pwd)"
REF_DIR="${REF_ROOT:-$DOCKER_DIR/refs}"
TMP="${TMP:-$DOCKER_DIR/work/arcashla_tmp}"
IMAGE="${IMAGE:-ncpeak/r:0.3}"
IMGT_BRANCH="${IMGT_BRANCH:-3510}"   # IMGTHLA 3.51.0, contemporaneous with arcasHLA 0.6.0

mkdir -p "$TMP" "$REF_DIR/models/arcasHLA"

echo "=== [1/4] Fetching IMGTHLA ${IMGT_BRANCH} (sparse: hla.dat + wmda) ==="
if [ ! -s "$TMP/imgt/hla.dat" ]; then
  docker run --rm -v "$TMP:/arcas" "$IMAGE" bash -c "
    set -e
    cd /arcas
    rm -rf imgt
    git clone --depth 1 --branch $IMGT_BRANCH --filter=blob:none --sparse \
       https://github.com/ANHIG/IMGTHLA.git imgt
    cd imgt
    git sparse-checkout set wmda hla.dat
    [ -f hla.dat.zip ] && unzip -o -q hla.dat.zip -d . && rm -f hla.dat.zip
    ls -l hla.dat"
fi

echo "=== [2/4] Assembling dat_IMGTHLA ==="
DEST="$REF_DIR/models/arcasHLA/dat_IMGTHLA"
rm -rf "$DEST"; mkdir -p "$DEST"
cp "$TMP/imgt/hla.dat" "$DEST/"
cp -r "$TMP/imgt/wmda" "$DEST/"
ls -l "$DEST"

echo "=== [3/4] Building dat/ref index (--rebuild) ==="
mkdir -p "$REF_DIR/models/arcasHLA/dat_ref"
docker run --rm \
  -v "$DEST:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/IMGTHLA" \
  -v "$REF_DIR/models/arcasHLA/dat_ref:/opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/ref" \
  "$IMAGE" bash -c 'set -e; export PATH=/opt/conda/envs/py3/bin:$PATH
    arcasHLA reference --rebuild
    ls -l /opt/conda/envs/py3/share/arcas-hla-0.6.0-2/dat/ref/'

echo "=== [4/4] Verify ==="
for f in hla.fasta hla.idx hla.p.json hla.convert.json; do
  [ -s "$REF_DIR/models/arcasHLA/dat_ref/$f" ] || { echo "[ERR] missing $f"; exit 1; }
done
chmod -R a+rX "$REF_DIR/models/arcasHLA"
echo "arcasHLA reference ready: $DEST and $REF_DIR/models/arcasHLA/dat_ref"
du -sh "$REF_DIR/models/arcasHLA"/*