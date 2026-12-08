#!/usr/bin/env bash
# Collect review overlays or measure existing masks for named study groups.
set -euo pipefail

if [[ ${1:-} == --help || $# -lt 4 ]]; then
    cat <<'EOF'
Usage: bash scripts/run_refined_mito_batch.sh {collect|measure} DATA_ROOT EXPORT_ROOT GROUP [GROUP ...]

DATA_ROOT contains GROUP_TEM folders and GROUP_pixel_sizes.csv files.
EXPORT_ROOT contains MitoNet_TEM_manually_refined_GROUP_results folders.
Paths are relative to the caller's directory unless absolute.
Use "-" for DATA_ROOT when collecting PNGs. Activate the Conda environment
before measuring. The launcher stops on the first failed group.
EOF
    [[ ${1:-} == --help ]] && exit 0
    exit 2
fi

mode=$1
data_root=$2
export_root=$3
shift 3
case "$mode" in
    collect|measure) ;;
    *) printf 'Unknown mode: %s\n' "$mode" >&2; exit 2 ;;
esac
repo_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)
export PYTHONPATH="$repo_dir${PYTHONPATH:+:$PYTHONPATH}"

for group in "$@"; do
    if [[ ! $group =~ ^[A-Za-z0-9][A-Za-z0-9_-]*$ ]]; then
        printf 'Invalid group name: %s\n' "$group" >&2
        exit 2
    fi
    results="$export_root/MitoNet_TEM_manually_refined_${group}_results"
    if [[ $mode == collect ]]; then
        python -m python.mito_review_pngs "$results"
    else
        python "$repo_dir/run_tem_headless_empanada_tem_morphometrics.py" \
            --input "$data_root/${group}_TEM" \
            --output "$results" \
            --measure-only \
            --pixel-size-map "$data_root/${group}_pixel_sizes.csv"
    fi
done
