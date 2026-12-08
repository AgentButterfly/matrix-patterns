#!/usr/bin/env bash
# Run from the matrix-patterns repository root using Git Bash.
# Block sizes transcribed from the whiteboard; verify bcsstk13=9,3 and bcsstk21=67.
trap 'echo "Interrupted."; exit 130' INT

while read -r matrix sizes; do
    for b in $sizes; do
        echo "========================================"
        echo "Running $matrix with block size $b"
        echo "========================================"

        python -m periodic_patterns.main "$matrix" \
            --b "$b" \
            --r-min 3 \
            --c-point 1 \
            --c-rule 2 \
            --c-hole 1 \
            --method both \
            --direction all

        status=$?
        if [ "$status" -eq 130 ]; then
            exit 130
        elif [ "$status" -ne 0 ]; then
            echo "FAILED: $matrix, b=$b (exit $status)" >> failed_experiments.txt
        fi
    done
done <<'MATRICES'
bcsstk01 3 6
bcsstk03 4 2 6
bcsstk04 6 3 2
bcsstk05 3 6 2
bcsstk06 6 14 7
bcsstk08 3 4
bcsstk09 3 6 9 12
bcsstk10 6 10 15 30
bcsstk11 3 6
bcsstk12 3 6 12
bcsstk13 9 3
bcsstk14 2 3 6
bcsstk15 2 3 6 12
bcsstk16 37 74 111
bcsstk17 6 12
bcsstk19 3 6 9
bcsstk20 3 6 9 12
bcsstk21 120 60 30 24 12 67 90 72
bcsstk22 2 3 6
bcsstk24 3 6 4
bcsstk25 2
bcsstk27 17 34 3 2
bcsstk30 2 3
MATRICES
