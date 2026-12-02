#!/usr/bin/env bash
# Run coverage-plan shards with an Octave installation already on PATH.
set -euo pipefail

if [[ ${1:-} == --worker ]]; then
    matrix_plan=$2
    matrix_name=$(basename "$matrix_plan" .plan.csv)
    printf 'Running %s\n' "$matrix_name"
    export MATRIX_COVERAGE_PLAN="$matrix_plan"
    export MATRIX_COVERAGE_PREFIX="$MATRIX_COVERAGE_RAW/$matrix_name"
    "${OCTAVE_CLI:-octave-cli}" --quiet --no-history --eval "
        addpath(getenv('MATRIX_COVERAGE_SCRIPTS'));
        export_periodic_coverage(getenv('MATRIX_COVERAGE_PLAN'), ...
            getenv('MATRIX_COVERAGE_PREFIX'), getenv('MATRIX_COVERAGE_INPUTS'));"
    exit
fi

if (( $# < 3 || $# > 4 )); then
    printf 'Usage: %s SHARD_DIRECTORY RAW_OUTPUT_DIRECTORY STIFFNESS_DATA_DIRECTORY [JOBS]\n' "$0" >&2
    exit 2
fi
matrix_shards=$1
matrix_jobs=${4:-1}
mkdir -p "$2"
export MATRIX_COVERAGE_RAW
MATRIX_COVERAGE_RAW=$(cd "$2" && pwd)
export MATRIX_COVERAGE_SCRIPTS
MATRIX_COVERAGE_SCRIPTS=$(cd "$(dirname "$0")" && pwd)
export MATRIX_COVERAGE_INPUTS="$3"
if compgen -G "$MATRIX_COVERAGE_RAW/*_summary.csv" > /dev/null ||
   compgen -G "$MATRIX_COVERAGE_RAW/*_rules.csv" > /dev/null; then
    printf 'Use an empty raw output directory: %s\n' "$MATRIX_COVERAGE_RAW" >&2
    exit 1
fi
shopt -s nullglob
matrix_plans=("$matrix_shards"/*.plan.csv)
if (( ${#matrix_plans[@]} == 0 )); then
    printf 'No plan shards found in %s\n' "$matrix_shards" >&2
    exit 1
fi
printf '%s\0' "${matrix_plans[@]}" | xargs -0 -n 1 -P "$matrix_jobs" bash "$0" --worker
