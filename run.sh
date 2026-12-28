#!/usr/bin/env bash
# Reproduce and verify the mutual-information probe.
set -euo pipefail

DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
PYTHON="${PYTHON:-python3}"
IMAGE="${IMAGE:-mutual-info-probe:v0.1}"

usage() {
  cat <<'HELP'
Usage: ./run.sh [option]

  (no option)    Run probe.py locally, verify invariants, compare with the release
                 data, and write results.json and mi_vs_gap.png only on success.
  --check-only   Verify the existing results.json and mi_vs_gap.png without rerunning.
  --docker       Build the Docker image, run the same verified calculation, and
                 copy the verified outputs into this directory.
  -h, --help     Show this help.

Environment: PYTHON (default: python3), IMAGE (default: mutual-info-probe:v0.1).
HELP
}

mode="${1:-run}"
if [[ $# -gt 1 ]]; then usage >&2; exit 2; fi
case "$mode" in
  run|--check-only|--docker) ;;
  -h|--help) usage; exit 0 ;;
  *) usage >&2; exit 2 ;;
esac

export MPLBACKEND=Agg
export PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1

TMP="$(mktemp -d "${TMPDIR:-/tmp}/mutual-info-probe.XXXXXX")"
CONTAINER=""
cleanup() {
  if [[ -n "$CONTAINER" ]]; then docker rm -f "$CONTAINER" >/dev/null 2>&1 || true; fi
  rm -rf -- "$TMP"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM

export MPLCONFIGDIR="${MPLCONFIGDIR:-$TMP/matplotlib}"

publish_outputs() {
  cp -- "$TMP/results.json" "$DIR/results.json"
  cp -- "$TMP/mi_vs_gap.png" "$DIR/mi_vs_gap.png"
  echo "Verified outputs written to $DIR"
}

if [[ "$mode" == "--check-only" ]]; then
  "$PYTHON" "$DIR/verify.py" "$DIR"
  exit 0
fi

if [[ "$mode" == "--docker" ]]; then
  command -v docker >/dev/null 2>&1 || { echo "FAIL: docker is not installed" >&2; exit 1; }
  docker build -t "$IMAGE" "$DIR"
  CONTAINER="$(docker create "$IMAGE" ./run.sh)"
  docker start -a "$CONTAINER"
  status="$(docker inspect -f '{{.State.ExitCode}}' "$CONTAINER")"
  if [[ "$status" != "0" ]]; then
    echo "FAIL: container exited with status $status" >&2
    exit 1
  fi
  docker cp "$CONTAINER:/app/results.json" "$TMP/results.json"
  docker cp "$CONTAINER:/app/mi_vs_gap.png" "$TMP/mi_vs_gap.png"
  publish_outputs
  exit 0
fi

"$PYTHON" - "$DIR/requirements.txt" <<'PY'
import sys
from importlib.metadata import PackageNotFoundError, version

if sys.version_info < (3, 12):
    sys.exit("FAIL: the pinned dependencies require Python >= 3.12 (tested with 3.13.5)")
bad = []
with open(sys.argv[1]) as f:
    for line in f:
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        name, expected = line.split("==")
        try:
            actual = version(name)
        except PackageNotFoundError:
            actual = "not installed"
        if actual != expected:
            bad.append(f"{name}: expected {expected}, found {actual}")
if bad:
    sys.exit("FAIL: dependency versions differ from requirements.txt:\n  " + "\n  ".join(bad))
PY

cp -- "$DIR/probe.py" "$TMP/probe.py"
cd -- "$TMP"
"$PYTHON" "$TMP/probe.py"
"$PYTHON" "$DIR/verify.py" "$TMP" --reference "$DIR/reference_results.json"
publish_outputs
