# Reproduce the periodic coverage experiments

The report covers 368 matrix–block-size pairs and 445 cost settings. It
keeps the settings of the earlier unbounded comparison, runs both types
of block grouping for those pairs, and includes all sizes from the later
BCS screen. The 48 BCS pairs initially screened only are labelled separately.

Each setting produces 12 direction rows, one for each combination of two
event types, two algorithms, and three scan directions.

## Full report

From the repository root, use Python 3.10 or later with NumPy, SciPy, and
openpyxl, and GNU Octave or MATLAB. The Bash examples use `curl` and
`sha256sum` to fetch and verify the external inputs. The Octave runner
expects an activated installation of `octave-cli` on `PATH`.

```bash
matrix_run=$(mktemp -d)
bash scripts/fetch_bcs_stiffness_data.sh "$matrix_run/inputs"
python3 scripts/generate_periodic_coverage_plan.py "$matrix_run/run_plan.csv" \
    --shard-dir "$matrix_run/shards"
bash scripts/run_periodic_coverage_octave.sh \
    "$matrix_run/shards" "$matrix_run/raw" "$matrix_run/inputs" 4
python3 scripts/assemble_periodic_coverage.py \
    "$matrix_run/run_plan.csv" "$matrix_run/raw" "$matrix_run/report" \
    --stiffness-data "$matrix_run/inputs" --check-benchmarks
```

The Octave runner takes the shard directory, a fresh raw output directory,
the external input directory, and an optional worker count that defaults
to 1. Set `OCTAVE_CLI` to select a different Octave executable. For a small
check, add `--matrix bcsstm22 --block-size 3` to the plan command and omit
`--check-benchmarks`. Repeat either filter for more matrices or sizes.
That flag checks the full export against every matching result row in the
two committed benchmark CSVs and expects the complete published scope.

The inputs fetched by the shell script are the three commit-pinned Matrix
Market copies used in the BCS runs. Existing files are verified before
reuse. An existing file with the wrong checksum produces an error.
[Input sources and independent cross-checks](bcs_block_groupings.md#reproduce)

For MATLAB, use the full plan in a single process in place of the Octave
runner. The exporter writes two CSVs at the specified prefix. Then run the
same Python assembly command.

```matlab
addpath('scripts');
experiment = '/path/to/run-directory';
mkdir(fullfile(experiment, 'raw'));
export_periodic_coverage( ...
    fullfile(experiment, 'run_plan.csv'), fullfile(experiment, 'raw', 'coverage'), ...
    fullfile(experiment, 'inputs'));
```

## Plan parameters

| Column | Meaning |
| --- | --- |
| `batch` | `historical` for the older unbounded run, `bcs_selected` for the 28 previously mined BCS pairs, or `bcs_screened` for the other 48 BCS pairs. |
| `matrix` | HB matrix name, without extension. The exporter checks the bundled MTX, the external input directory, then the bundled MAT data. |
| `block_size` | Side length of a block in matrix entries. Edge blocks preserve their actual dimension. |
| `point_cost` | Cost of leaving one occupied block outside the selected rules. The published runs use 1. |
| `rule_cost` | Cost of selecting one periodic interval. The historical settings come from the original CSV. The BCS settings use both 5 and 2. |
| `hole_cost` | Cost of a period step missing the relevant event type. The published runs use 1. |
| `max_period` | Inclusive period cap in block units. `Inf` leaves it unbounded in the historical cases. The new BCS settings use 348, the largest period observed in the earlier unbounded benchmark. |

The algorithms require at least three observed occurrences per interval.
Support grouping matches block shape and nonzero locations. Exact block
grouping also requires the same coefficient values. Both groupings use
both interval algorithms. With-holes intervals permit missing steps.
Exact intervals require a matching block at each step of the interval.

## Reading the report

- **By direction** and `direction_summary.csv` include all configurations,
  including zero coverage. The denominator for coverage is all occupied
  blocks for that matrix and size. The grid count also includes empty
  positions. `event_types_detected` counts distinct block groups with a
  selected rule. `selected_rules` counts the periodic runs themselves.
- **By period** and `period_summary.csv` give the selected period and the
  number of actual matches. `unique_matched_blocks` counts a block once
  within each period. `newly_covered_by_this_period` attributes the block
  to the first rule that covered it within the scan.
- **Selected rules** and `selected_rules.csv` list each rule's scan line,
  group, period, endpoints, observed matches, and hole positions. The
  scan line is the row index, column index, or signed diagonal offset
  `j − i`. The real block coordinates use 1-based `i:j` notation.
  `span_slots` includes the theoretical steps that are holes.
  `occupied_blocks_on_line` gives the local coverage denominator.
  A hole can be empty or contain a block of a different event type.

Scans are independent, and one block can match multiple periods or be
covered in multiple directions. The assembly script checks scan totals
against selected rules, reconstructs the block groups and coordinates
from the sparse inputs, and reads back the workbook to verify row counts.

## Reproduce the initial block-size screen

The MATLAB script `compare_bcs_block_groupings` replays the original
screening and selected-size comparison. It uses `compare_block_sizes`,
which requires Tablicious under Octave. The full legacy sweeps on the two
largest stiffness matrices can take substantially longer in Octave.
`audit_bcs_block_screen.py` reproduces the same screening columns with
independent sparse grouping.

```bash
python3 scripts/audit_bcs_block_screen.py "$matrix_run/inputs" \
    "$matrix_run/audited_screen.csv" --check-reference
```

To cross-check the two large cases with the legacy MATLAB screen, run the
following after adding `scripts` to the path and loading Tablicious if
using Octave.

```matlab
verify_bcs_block_screen('bcsstk17', 96, '/path/to/inputs', '/path/to/audited_screen.csv');
verify_bcs_block_screen('bcsstk18', 64, '/path/to/inputs', '/path/to/audited_screen.csv');
```
