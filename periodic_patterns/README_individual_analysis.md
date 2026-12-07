# Individual periodicity analysis

## Installation

Copy `main.py` (replace the existing file) and `reporting.py` (new file) into `periodic_patterns/`. Keep all existing periodicity modules unchanged. Use the latest `block_selection.py` and `scripts/download_data.m` from the automatic-download update: main reuses its `get_matrix()` function for local name/path resolution and optional MATLAB download. The optional test file belongs in `periodic_patterns/tests/`.

From the repository root:

```bash
python -m periodic_patterns.main --c-rule 2
python -m periodic_patterns.main bcsstk13 --b 2 --method both --r-min 3 --c-point 1 --c-rule 2 --c-hole 1
python -m periodic_patterns.main bcsstk16 --b 111 --method both --r-min 3 --c-point 1 --c-rule 2 --c-hole 1
```

Block sizes remain manually chosen. With no matrix argument a synthetic example is used. Default parameters are unchanged (b=2, r_min=3, c_point=1, c_rule=5, c_hole=1, both methods, all directions, no period cap). The commands above explicitly select c_rule=2, as in previous experiments. `--no-download` prevents automatic download. `--matlab` specifies the MATLAB executable. `--output-dir` changes the results root. `--method exact` or `--method holes` runs only one algorithm. `--direction row`, `column`, or `diagonal`, `--alpha`, and `--line` are diagnostic filters; unprocessed blocks remain residual, and denominators are always the full matrix or full event. `--show-rules` prints individual rules if needed. `--no-progress` disables progress messages.

## Output

Each execution creates a new directory `results/matrices/<matrix>/b<b>/run_<timestamp>_<unique suffix>/` (different configurations and repeated runs never overwrite one another).

| File | Content |
|---|---|
| `matrix_properties.csv` | A1–A7, A10, A13 only |
| `configuration.json` | H5–H10; diagnostic filters if used |
| `event_details.json` | C1, C2, C5: event support and complete occurrence set |
| `<method>/summary.csv` | B1–B11, F1–F5, F9–F14, selected interval counts per direction and total |
| `<method>/complementarity.csv` | Eight disjoint directional membership categories |
| `<method>/events.csv` | Retained event statistics (C6–C34, excluding deleted criteria) |
| `<method>/event_intervals.json` | C22: maps event IDs to interval IDs in that method's intervals.csv |
| `<method>/intervals.csv` | D1–D12, D19, D22, D23; interval_id is a join key |
| `<method>/periods.csv` | E1, E2, E4–E7, E10 |
| `<method>/period_events.csv` | E8: coverage per (period,event) |
| `comparison.csv` | G1, G2, G5, G8; only if both algorithms are run |
| `comparison_events.csv` | G10; only if both algorithms are run |

CSV files have headers even if there are no selected intervals. CSV ratios are stored as fractions in [0,1] (0.3956 = 39.56%), except differences and cost savings can be negative. Terminal displays percentages. Undefined ratios (empty denominator) and untested directions are blank in CSV. All events are listed, including ones with zero coverage. Ties are retained, separated by `|` in CSV. Best coverage and cost directions consider only evaluated directions. In a restricted run, complementarity is membership in the analyzed coverage sets only, not a conclusion about untested directions.

### Coordinate conventions and reconstruction

Event bitmap is stored as a sparse binary bitmap (`shape` and `nonzero_coordinates`), avoiding dense b-by-b strings. Shape is necessary encoding information for partial boundary supports, not an extra statistic. `G` is a list of global block coordinates. Coordinates are 1-based. Rows: `(line,t)`; columns: `(t,line)`; diagonals: `(t,t+line)`, with signed `line=j-i`. All signed diagonals are analyzed by default. Interval `a` is exported as `tau % p` (0 through p-1), while the original solver uses 1 through p internally. This changes only the exported residue convention. A theoretical interval can be reconstructed from `(tau,p,r)`; intersect its mapped coordinates with G to get actual occurrences. Removed coordinate lists are not stored redundantly. `event_intervals.json` gives the interval IDs, rather than duplicating their records. `distinct_periods` in events.csv is a JSON list.

### Cost and coverage conventions

Occupied blocks (not scalar entries or empty block positions) are the denominator. The occupied count is not exported as a separate A9 statistic, but is used internally. Combined coverage is a set union across independently optimized directions. All independently selected rules are retained for combined cost, and only the uncovered residual is paid per point. Combined cost may exceed baseline. Interval overlap refers to earlier rules in the same event/line/direction greedy run, not cross-direction overlap. Period coverage deduplicates all actual coordinates of that period across events and directions; different periods may overlap. E10 counts unique (direction,line) pairs. G5 and G10 differences mean holes minus exact (not absolute differences). All costs are proxies for positions only. No joint rule optimization or automatic block-size selection is performed.

### Python access

```python
from periodic_patterns.main import run_experiment, load_matrix
from periodic_patterns import Config

A = load_matrix('data/raw/HB/bcsstk13.mtx')
x = run_experiment(A, Config(b=2, c_rule=2), name='bcsstk13')
print(x.reports['holes'].summary())
events = list(x.reports['holes'].event_rows())
intervals = x.reports['holes'].interval_rows
path = x.save()
```

The `MatrixExperiment` object and `run_experiment()` are the reusable entry points for the future benchmark. Exports are written when one experiment completes, not continuously during the greedy search.

## Testing

```bash
python -m pytest periodic_patterns/tests -q
```

The additional reporting tests cover coverage unions and complementarity, negative combined cost savings, ties, holes, reconstruction from exported parameters, empty results, restricted analyses, multiple events, and comparisons.
