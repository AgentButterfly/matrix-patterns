#!/usr/bin/env python3
"""Independently reproduce the initial upper-triangle BCS screening metrics."""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from scipy.io import loadmat, mmread


REPO = Path(__file__).resolve().parents[1]
MATRICES = ("bcsstk02", "bcsstk17", "bcsstk18", "bcsstm01", "bcsstm02", "bcsstm03", "bcsstm22")
SMALL_SIZES = (1, 2, 3, 4, 6, 8, 12, 14, 16, 20, 24, 32)
LARGE_SIZES = (8, 12, 16, 24, 32, 48, 64, 96)
COLUMNS = (
    "matrix", "BlockSize", "NonzeroBlocks", "TotalBlocks", "UpperNonzeroBlocks",
    "UpperTotalBlocks", "BlockHalfBandwidth", "BlockTridiagonal", "DistinctSupports",
    "BlocksInRepeatedSupports", "DistinctExactBlocks", "BlocksInExactRepeats",
    "TransposePairs", "LargestRepeatedSupport", "LargestRepeatedExact", "SelectedForMining",
)


def load_matrix(name, stiffness_data):
    if name.startswith("bcsstk"):
        return mmread(stiffness_data / f"{name}.mtx").tocoo()
    entry = loadmat(REPO / "data/raw/HB" / f"{name}.mat", simplify_cells=True)
    return entry["Problem"]["A"].tocoo()


def summarize(matrix, size):
    order = matrix.shape[0]
    grid = (order + size - 1) // size
    blocks = defaultdict(list)
    for row, col, value in zip(matrix.row.tolist(), matrix.col.tolist(), matrix.data.tolist()):
        block_i, block_j = row // size, col // size
        if value and block_i <= block_j:
            blocks[block_i, block_j].append((row % size, col % size, value))

    support, equality = Counter(), Counter()
    for (i, j), entries in blocks.items():
        height, width = min(size, order - i * size), min(size, order - j * size)
        ordered = tuple(sorted(entries))
        equality[height, width, ordered] += 1
        support[height, width, tuple((r, c) for r, c, _ in ordered)] += 1

    twice_pairs = 0
    for (height, width, template), count in equality.items():
        transpose = (width, height, tuple(sorted((c, r, value) for r, c, value in template)))
        if transpose == (height, width, template):
            twice_pairs += count * (count - 1)
        else:
            twice_pairs += count * equality[transpose]

    half_bandwidth = max((j - i for i, j in blocks), default=0)
    upper = len(blocks)
    occupied = 2 * upper - sum(i == j for i, j in blocks)
    support_sizes = [count for count in support.values() if count >= 2]
    equal_sizes = [count for count in equality.values() if count >= 2]
    return [
        size, occupied, grid ** 2, upper, grid * (grid + 1) // 2, half_bandwidth,
        int(half_bandwidth <= 1), len(support), sum(support_sizes), len(equality),
        sum(equal_sizes), twice_pairs // 2, max(support_sizes, default=0),
        max(equal_sizes, default=0),
    ]


def select_sizes(screen):
    selected = {screen[0][0]}
    for column in (8, 10):  # Counts of blocks in repeated support/equality groups.
        ranked = sorted(
            (row for row in screen if row[0] > 1 and row[column] > 0),
            key=lambda row: (-row[column], row[0]),
        )
        selected.update(row[0] for row in ranked[:2])
    for column in (12, 13):  # Sizes of the largest repeat groups.
        eligible = [row[0] for row in screen if row[0] > 1 and row[column] >= 3]
        if eligible:
            selected.add(max(eligible))
    return selected


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stiffness_data", type=Path, help="directory with the three additional MTX inputs")
    parser.add_argument("output", type=Path, help="audit CSV in the same schema as the committed screen")
    parser.add_argument("--check-reference", action="store_true", help="compare all columns with the committed screen")
    args = parser.parse_args()
    output = []
    for name in MATRICES:
        matrix = load_matrix(name, args.stiffness_data)
        sizes = LARGE_SIZES if matrix.shape[0] > 10000 else SMALL_SIZES
        screen = [summarize(matrix, size) for size in sizes]
        selected = select_sizes(screen)
        output.extend([name, *row, int(row[0] in selected)] for row in screen)

    if args.check_reference:
        with (REPO / "results/bcs_block_size_screening.csv").open(newline="") as stream:
            reference = list(csv.reader(stream))
        assert reference[0] == list(COLUMNS), "Unexpected reference screen columns"
        assert reference[1:] == [[str(value) for value in row] for row in output], "Screening mismatch"
        print(f"All {len(output)} rows match the committed block-size screen.")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(output)


if __name__ == "__main__":
    main()
