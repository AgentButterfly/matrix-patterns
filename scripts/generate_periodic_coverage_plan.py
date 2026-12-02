#!/usr/bin/env python3
"""Build a coverage plan from the two checked-in BCS experiment reports."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
FIELDS = ("batch", "matrix", "block_size", "point_cost", "rule_cost", "hole_cost", "max_period")
DENSE_FIRST_SIZES = {"bcsstk13", "bcsstk14", "bcsstk15", "bcsstk16", "bcsstk17", "bcsstk18"}


def read_csv(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_plan(path, jobs):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(jobs)


def make_jobs():
    historical = read_csv(REPO / "results/periodic_supports_comparison.csv")
    screening = read_csv(REPO / "results/bcs_block_size_screening.csv")
    jobs = {("historical", *(row[field] for field in FIELDS[1:])) for row in historical}
    period_cap = max(
        int(row[field])
        for row in historical
        for field in ("holes_max_selected_period", "exact_max_selected_period")
    )
    for row in screening:
        batch = "bcs_selected" if row["SelectedForMining"] == "1" else "bcs_screened"
        for rule_cost in ("5", "2"):
            jobs.add((batch, row["matrix"], row["BlockSize"], "1", rule_cost, "1", str(period_cap)))
    return sorted(jobs, key=lambda job: (job[1], int(job[2]), -float(job[4])))


def write_shards(directory, jobs):
    directory.mkdir(parents=True, exist_ok=True)
    if any(directory.glob("*.plan.csv")):
        raise ValueError(f"{directory} already contains plans. Use a fresh shard directory.")
    by_matrix = defaultdict(list)
    for job in jobs:
        by_matrix[job[1]].append(job)
    for matrix, settings in by_matrix.items():
        finest = min(int(job[2]) for job in settings)
        if matrix in DENSE_FIRST_SIZES and any(int(job[2]) > finest for job in settings):
            first = [job for job in settings if int(job[2]) == finest]
            write_plan(directory / f"{matrix}-{finest}.plan.csv", first)
            settings = [job for job in settings if int(job[2]) > finest]
        write_plan(directory / f"{matrix}.plan.csv", settings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="full run plan CSV")
    parser.add_argument("--matrix", action="append", help="limit to this matrix; repeat to select several")
    parser.add_argument("--block-size", type=int, action="append", help="limit to this size; repeat as needed")
    parser.add_argument("--shard-dir", type=Path, help="optional directory for separate worker plans")
    args = parser.parse_args()
    jobs = [
        job for job in make_jobs()
        if (args.matrix is None or job[1] in args.matrix)
        and (args.block_size is None or int(job[2]) in args.block_size)
    ]
    if not jobs:
        parser.error("no matrix–block-size pairs match your filters")
    if args.shard_dir:
        write_shards(args.shard_dir, jobs)
    write_plan(args.output, jobs)
    pairs = {(job[1], job[2]) for job in jobs}
    print(f"Wrote {len(jobs)} settings for {len(pairs)} matrix–block-size pairs.")


if __name__ == "__main__":
    main()
