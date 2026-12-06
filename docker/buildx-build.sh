#!/usr/bin/env bash
# Build with a dedicated buildkit builder, keeping its cache on sdb
# Background: HOME is not writable inside a dsh session, so buildx cannot create its
#       configuration under ~/.docker;
#       DOCKER_CONFIG is therefore pointed at a directory inside the repo so this runs
#       both on the host and in a sandbox.
set -euo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")" && pwd)"   # -> docker/
# The build context is docker/, not the repo root: the Dockerfile COPYs third-party
# archives by paths such as refs/tools/cpat-3.0.5.zip, which only resolve against
# docker/, and docker/.dockerignore is only honoured when the context is docker/.
CTX_DIR="$DOCKER_DIR"
cd "$DOCKER_DIR"
export DOCKER_CONFIG="$PWD/.docker-cli"     # buildx CLI config dir (not tracked by git)
mkdir -p "$DOCKER_CONFIG"

# Docker Hub is unreachable directly, so even buildkit's own image needs a China mirror
BUILDKIT_IMAGE="${BUILDKIT_IMAGE:-docker.m.daocloud.io/moby/buildkit:buildx-stable-1}"

if ! docker buildx ls | grep -q '^ncpeak'; then
  echo "[init] creating builder: ncpeak (docker-container, image=$BUILDKIT_IMAGE)"
  docker buildx create \
    --name ncpeak \
    --driver docker-container \
    --driver-opt network=host \
    --driver-opt "image=$BUILDKIT_IMAGE" \
    --buildkitd-config "$DOCKER_DIR/buildx-builder.toml" \
    --use
else
  docker buildx use ncpeak
fi

docker buildx inspect --bootstrap >/dev/null

# Where the archives live. TOOLS_DIR holds the downloaded third-party packages the
# Dockerfile copies in. DATA_DIR holds the reference data (genome, annotation,
# star_index) and RESTRICTED_DIR the licence-restricted software (NetMHCpan,
# NetChop, DeepTAP, TABR-BERT); both are mounted at run time and never copied, so
# this script only reports them and never passes them to the build.
# TOOLS_DIR defaults to the path the Dockerfile already uses, and each of the three
# can be set from the environment instead of being passed through as --build-arg:
#   TOOLS_DIR=/srv/ncpeak/tools ./buildx-build.sh
# Everything after these defaults is passed through verbatim, so --build-arg still
# overrides an individual archive when only one of them lives elsewhere.
BUILD_ARGS=()
[ -n "${TOOLS_DIR:-}" ] && BUILD_ARGS+=(--build-arg "TOOLS_DIR=$TOOLS_DIR")
echo "[ctx] tools: ${TOOLS_DIR:-refs/tools} (copied at build time, inside $CTX_DIR)"
echo "[ctx] data:  ${DATA_DIR:-refs/data} (mounted at run time, not copied)"
echo "[ctx] restricted: ${RESTRICTED_DIR:-refs/tools-restricted} (mounted at run time, not copied)"

# Default to a Dockerfile inside the context and to the context itself, so that
#   ./buildx-build.sh -t ncpeak/base:0.7
# and
#   ./buildx-build.sh -f Dockerfile.r -t ncpeak/r:0.3
# both work. Anything passed explicitly (including --build-arg) wins.
exec docker buildx build -f "${DOCKERFILE:-Dockerfile.base}" "${BUILD_ARGS[@]}" "$@" "$CTX_DIR"
