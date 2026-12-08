#!/usr/bin/env bash
# Run headless mitochondrial segmentation for explicit input/output pairs.
set -euo pipefail

if [[ ${1:-} == --help || $# -lt 4 || $(( ($# - 2) % 2 )) -ne 0 ]]; then
    cat <<'EOF'
Usage: bash scripts/run_mito_batch.sh MODEL_YAML WEIGHTS INPUT OUTPUT [INPUT OUTPUT ...]

Run inside the activated Empanada Conda environment. Each INPUT is a TIFF
or directory, and each OUTPUT is its results directory. Paths are relative
to the caller's directory unless absolute. Stops on the first failed run.

Environment overrides: DEVICE (cpu), TILE_SIZE (1024), DOWNSAMPLING (2),
THREADS (4), and NUMBA_CACHE_DIR (under TMPDIR or /tmp by default).
EOF
    [[ ${1:-} == --help ]] && exit 0
    exit 2
fi

model_config=$1
model_weights=$2
shift 2
repo_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)

for model_file in "$model_config" "$model_weights"; do
    if [[ ! -f $model_file || ! -r $model_file ]]; then
        printf 'Cannot read model file: %s\n' "$model_file" >&2
        exit 2
    fi
done

export NO_ALBUMENTATIONS_UPDATE=1
export NUMBA_CACHE_DIR="${NUMBA_CACHE_DIR:-${TMPDIR:-/tmp}/numba_${USER:-$(id -un)}}"
mkdir -p -- "$NUMBA_CACHE_DIR"

while (( $# )); do
    input=$1
    output=$2
    shift 2
    printf 'Processing %s → %s\n' "$input" "$output"
    python "$repo_dir/run_tem_headless_empanada_tem_updated.py" \
        --input "$input" \
        --output "$output" \
        --mito-config "$model_config" \
        --mito-weights "$model_weights" \
        --device "${DEVICE:-cpu}" \
        --tile-size "${TILE_SIZE:-1024}" \
        --downsampling "${DOWNSAMPLING:-2}" \
        --threads "${THREADS:-4}"
done
