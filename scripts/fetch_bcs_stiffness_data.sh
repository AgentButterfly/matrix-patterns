#!/usr/bin/env bash
# Fetch the three pinned Matrix Market files used in the BCS experiment.
set -euo pipefail

if (( $# != 1 )); then
    printf 'Usage: %s OUTPUT_DIRECTORY\n' "$0" >&2
    exit 2
fi
mkdir -p "$1"
matrix_dir=$(cd "$1" && pwd)
matrix_temp=$(mktemp -d "$matrix_dir/.download.XXXXXX")
trap 'rm -rf "$matrix_temp"' EXIT

fetch() {
    local name=$1 checksum=$2 url=$3
    if [[ -e "$matrix_dir/$name" ]]; then
        printf '%s  %s\n' "$checksum" "$matrix_dir/$name" | sha256sum --check
        return
    fi
    curl --fail --silent --show-error --location --retry 2 "$url" -o "$matrix_temp/$name"
    printf '%s  %s\n' "$checksum" "$matrix_temp/$name" | sha256sum --check
    mv -n "$matrix_temp/$name" "$matrix_dir/$name"
    printf '%s  %s\n' "$checksum" "$matrix_dir/$name" | sha256sum --check --status
}

fetch bcsstk02.mtx 4f2cd19660ae1d87ef3a4be405268e785713229d66bac2e775589058c520bee9 \
    https://raw.githubusercontent.com/luise-haller/sparse-linear-solver-optimization/790e2eccb8589ba034f82edb5316679676980671/matrices/bcsstk02.mtx
fetch bcsstk17.mtx bf393b1dbcacca53a9f38ff6d9c33d2c20dcc0614774a2b548d18f29f610000f \
    https://raw.githubusercontent.com/Jie211/solver_python/68feda1d9b7bb647cbda39376995f7f49bbba746/matrix/bcsstk17.mtx
fetch bcsstk18.mtx 87bb52efd8390708d15237269b2a914e751d1e8a4fb4b8906f1158165a823311 \
    https://raw.githubusercontent.com/treid5/BayesCGKrylovPrior/b382ee790ad37bfd00a801b133b2814b4e78af50/Matrices/bcsstk18.mtx
