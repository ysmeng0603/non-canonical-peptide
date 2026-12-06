#!/usr/bin/env bash
# Build the R layer. buildkit resolves image names without a registry prefix against
# Docker Hub, which is unreachable from this host, so the base image is first copied
# under a registry-prefixed name and referenced from there.
set -euo pipefail
DOCKER_DIR="$(cd "$(dirname "$0")" && pwd)"
export DOCKER_CONFIG="$DOCKER_DIR/.docker-cli"; mkdir -p "$DOCKER_CONFIG"

LOCAL_BASE="${LOCAL_BASE:-ncpeak/base:0.3}"
REGISTRY="${REGISTRY:-127.0.0.1:5000}"
BASE_TAG="${BASE_TAG:-0.3}"
REG_BASE="$REGISTRY/ncpeak/base:${BASE_TAG}"

# Docker Hub is unreachable and the image mirror is read-only (403), so a local
# registry is started here: push base to it and buildkit can resolve the name
# (the insecure registry is already configured in buildkitd).
if ! curl -sf "http://$REGISTRY/v2/" >/dev/null 2>&1; then
  echo "[registry] starting local registry ($REGISTRY)"
  docker rm -f registry-ncpeak >/dev/null 2>&1 || true
  docker run -d --name registry-ncpeak -p "127.0.0.1:5000:5000" \
    -v "$DOCKER_DIR/buildkit/registry:/var/lib/registry" --restart unless-stopped \
    docker.m.daocloud.io/library/registry:2 >/dev/null
  sleep 3
fi

if ! docker image inspect "$REG_BASE" >/dev/null 2>&1; then
  echo "[push] $LOCAL_BASE -> $REG_BASE"
  docker tag "$LOCAL_BASE" "$REG_BASE"
  docker push "$REG_BASE" >/dev/null
fi

cd "$DOCKER_DIR"
# Build context is docker/ (same as buildx-build.sh): Dockerfile.r only needs this
# directory, and docker/.dockerignore keeps the large reference data out.
exec docker buildx build --progress=plain -f Dockerfile.r -t "ncpeak/r:${BASE_TAG}" --load --build-arg BASE_TAG="$BASE_TAG" "$@" "$DOCKER_DIR"
