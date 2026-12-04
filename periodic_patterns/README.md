# Periodic patterns — Python research implementation

A standalone, object-oriented implementation of the agreed mathematical pipeline. Copy the entire `periodic_patterns/` directory into the repository root. This is a new package; it does not replace or call the old MATLAB scripts. No files outside the package need to be changed.

## Installation and first run

From the repository root (the **parent** of `periodic_patterns/`), using Python 3.10 or later:

```bash
python -m pip install -r periodic_patterns/requirements.txt
python -m periodic_patterns.main --show-rules
python -m pytest periodic_patterns/tests -q
```

Run a real matrix (replace the path with your own):

```bash
python -m periodic_patterns.main data/raw/HB/bcsstk01.mat --b 2 --direction diagonal --show-rules
python -m periodic_patterns.main data/raw/HB/bcsstk01.mtx --b 2 --r-min 3 --c-rule 2 --method holes
```

The loader supports Matrix Market (`.mtx`, `.mtx.gz`) and standard MATLAB files containing `A` or `Problem.A` (not HDF5 MATLAB v7.3 files). All directions are independent, and diagonal means **all** lines `j-i=d`, not just the main diagonal. Use `--alpha 1 --line 2` to isolate one event/line. If filtering, printed denominators refer only to the filtered distributions. Run `python -m periodic_patterns.main --help` for all options.

## Source map

| File | Purpose |
|---|---|
| `config.py` | Immutable experiment parameters; no hidden globals. |
| `block.py` | `Block`: position, shape, bitmap, event type. |
| `event.py` | `Event`: event ID alpha, shape, bitmap, occurrence set G. |
| `matrix_analysis.py` | `construct_G(A,b)`: group occupied blocks by support. |
| `distributions.py` | `Distribution`, `construct_D`: 1D event occurrences by direction and line. |
| `periods.py` | Candidate periods, residue classes, mathematical period bound. |
| `interval.py` | `Interval`, `Selection`, `GreedyResult`: shared output objects and gains. |
| `exact_intervals.py` | Construct maximal exact intervals before greedy. |
| `greedy_exact.py` | Greedy selection over a static list, using explicit membership tests. |
| `hole_intervals.py` | `HoleClass`, `EndpointSearch`: static H and dynamic sparse prefix search. |
| `greedy_holes.py` | Dynamic greedy loop, recomputing best endpoints for each class. |
| `main.py` | Matrix loader, inspectable preparation function, CLI, demonstration. |
| `tests/test_algorithms.py` | Unit and end-to-end tests, including brute-force references. |

## Step-by-step in Python or a notebook

Each intermediate object is accessible independently; do not use the CLI if you want to manipulate individual objects.

```python
from periodic_patterns import (
    Config, construct_G, construct_D, candidate_periods,
    construct_residue_classes, construct_exact_intervals,
    construct_hole_prefix, best_hole_interval,
    greedy_exact, greedy_holes,
)
from periodic_patterns.main import example_matrix, load_matrix

config = Config(b=2, r_min=3, c_point=1, c_rule=5, c_hole=1)
A = example_matrix()  # or load_matrix('path/to/matrix.mtx')

# Step 1: G_alpha
analysis = construct_G(A, config.b)
print(analysis.grid_shape)
print(analysis.blocks)
print(analysis.events)
print(analysis.G)

# Step 2: directional distributions
D = construct_D(analysis)
print(list(D))  # available keys (alpha, direction, line)
d = D[1, 'diagonal', 2]  # this key exists in the demonstration matrix
print(d.positions)

# Step 3A: exact periods and classes
P_exact = candidate_periods(d, config, 'exact')
classes_exact = construct_residue_classes(d, P_exact)
print(P_exact)
print(classes_exact)

# Step 4A: maximal exact intervals (static)
exact_intervals = construct_exact_intervals(classes_exact, config.r_min)
for I in exact_intervals:
    print(I.tau, I.p, I.r, I.occurrences)

# Step 5A: greedy exact
exact = greedy_exact(d, exact_intervals, config)
print(exact.selected_intervals, exact.residual)

# Step 3B: exhaustive periods and classes for holes
P_holes = candidate_periods(d, config, 'holes')
classes_holes = construct_residue_classes(d, P_holes)

# Step 4B: static hole prefixes for classes that can contain r_min actual hits
hole_classes = {
    key: construct_hole_prefix(cls)
    for key, cls in classes_holes.items()
    if len(cls.positions) >= config.r_min
}
print(hole_classes)

# Inspect one dynamic endpoint search without starting the greedy loop.
cls = hole_classes[1, 1]
R = set(d.positions)  # all actual occurrences initially uncovered
search = best_hole_interval(cls, R, config)
print(cls.H, search.Q, search.A, search.B)
print(search.prefix_min, search.endpoint_gains)
print(search.interval, search.gain)

# Simulate previous coverage by editing R, without altering original D.
R.difference_update({1, 2, 3})
print(best_hole_interval(cls, R, config))

# Step 5B: greedy holes (starts from the complete D)
holes = greedy_holes(d, hole_classes, config)
for s in holes.selected:
    print(s.interval.tau, s.interval.p, s.interval.r)
    print(s.interval.occurrences, s.interval.holes)
    print(s.interval.matched_blocks, s.interval.hole_blocks)
    print(s.newly_covered, s.overlap, s.gain)
print(holes.residual, holes.coverage, holes.representation_cost)
```

`prepare(d, config)` from `main.py` provides an optional shorthand for the static steps, exposing `P_exact`, `P_holes`, `exact_classes`, `hole_classes`, and `exact_intervals`. `run_exact(prepared, config)` and `run_holes(prepared, config)` return results for that single distribution. Reuse prepared data when only costs change. Rebuild when changing `r_min` or `p_max`, and reconstruct G/D when changing `b`.

## Mathematical conventions

- Matrix and block coordinates, local bitmap coordinates, event IDs and line positions are **1-based** (consistent with the research notation). `EndpointSearch.i`, `.j`, and `.best_start` are **0-based Python array indices**. `a` is in 1..p; residue zero is represented by p.
- Blocks are nonempty; edge blocks retain their actual shape. Bitmap is stored as a sparse tuple of local nonzero coordinates. Two blocks have the same event type iff their shapes and bitmap match. Coefficients do not participate in this version. No dense matrix copy is required for sparse input.
- `G` is a dictionary from event ID to a set of block coordinates. Event IDs are local to the matrix and partition, assigned deterministically in lexicographic block-coordinate order.
- A distribution `d` is keyed by `(alpha, direction, line)`. `positions` is a sorted tuple. `D` is the set of actual occurrences. `bounds` are the physical scan-line limits. Rows: `(line,t)`; columns: `(t,line)`; diagonals: `(t,t+line)`.
- `Interval.tau` is the first actual occurrence, `p` the period, `r` the number of theoretical slots, `actual_count` the number of actual occurrences. In an exact interval `r == actual_count`; in a holes interval `r == actual_count + hole_count`. `holes` are only expanded on request. The theoretical progression is a Python `range`.
- A hole is a position where this event does not occur: it can be an empty block or a block of another event. Already covered occurrences are never holes.

## Algorithms

### Period generation

For the exact method, generate positive pair differences. For holes, exhaustively generate all integers from 1 to `p_max_effective`. Both methods apply the safe, cost-independent bound `floor((max(D)-min(D))/(r_min-1))`, optionally capped by `Config.p_max`. A period above this bound cannot contain enough actual occurrences. If there are fewer than `r_min` actual occurrences, no candidate periods are generated. Nonempty residue classes are constructed using `(t-1) % p + 1`.

### Exact method

For each period and residue, traverse the sorted actual occurrences; start a new run at a gap different from the period. Retain every maximal run of at least `r_min` hits. Candidate construction is independent of costs. At each greedy iteration, evaluate `c_point * |I ∩ R| - c_rule` for every candidate, select the maximum strictly positive gain, and remove its actual occurrences from R. Maximal intervals dominate subintervals for a constant rule cost and unrestricted overlap. No incidence matrix is needed in this readable version.

### Holes method

For one residue class with actual occurrences `x[0], ..., x[n-1]`, the cumulative hole count is

```
H[j] = (x[j] - x[0]) // p - j
```

For endpoints i and j, the hole count is `H[j] - H[i]` and the actual count is `j-i+1`. The optimal endpoints can be chosen among actual occurrences: removing leading or trailing holes cannot worsen gain (nonnegative hole cost, fixed rule cost).

At every greedy iteration use the current residual set R to compute:

```
Q[0] = 0
Q[j+1] = Q[j] + c_point * (x[j] in R)
A[i] = Q[i]   - c_hole * H[i]
B[j] = Q[j+1] - c_hole * H[j]
gain(i,j) = B[j] - A[i] - c_rule
```

The constraint `j-i+1 >= r_min` means that when j increases, exactly one new left endpoint `i=j-r_min+1` becomes eligible. Keep the running minimum of A among eligible starts and its index. This finds the best interval in O(n) per class per greedy iteration without enumerating theoretical slots or all endpoint pairs. `EndpointSearch` exposes all intermediate arrays. The greedy loop compares the best interval from each class, chooses the largest positive gain, updates R, and recomputes endpoints. Only the class membership and H are static. All actual hits, even previously covered ones, count towards `r_min`.

### Objective and output

Both methods minimize the same proxy objective greedily:

```
representation_cost = c_rule * number_of_selected_rules
                    + c_hole * total_holes_in_selected_rules
                    + c_point * number_of_residual_occurrences
```

Each `Selection` records the interval, newly covered positions, overlaps and marginal gain. `GreedyResult` exposes covered/residual sets, baseline and final cost, total holes, and coverage (a fraction, not a percent). Repeated holes are charged per rule. The algorithms stop when no positive gain remains. Neither guarantees a globally optimal collection of rules.

### Implementation choices and limitations

- Default parameters: `b=2`, `r_min=3`, `c_point=1`, `c_rule=5`, `c_hole=1`, no extra maximum period cap. Modify `Config` or CLI options. The rule cost is constant for all intervals in this initial version. Costs are proxy units, not bits or bytes.
- Deterministic ties: smaller period and residue representative first; exact candidates then earlier start/end; holes candidates within a class favor the earliest maximizing end, then earliest minimizing start. This is an explicit choice, not a mathematical requirement.
- The exhaustive holes period search and the explicit exact greedy loop may be slow on large distributions. This implementation deliberately prioritizes inspectability over aggressive optimization. No cost-dependent period/class pruning or sparse incidence matrix is used. Prefix arithmetic with fractional floating-point costs can be sensitive to roundoff; integer costs are recommended initially.
- This release implements support/bitmap grouping only, as on the whiteboard. Numerical block equality, anti-diagonal directions, cross-direction combined greedy selection, matrix-wide dictionaries/coefficients in the cost, and Excel export are not included. It is not a full lossless compressor. Outputs are Python objects and an optional CLI summary.
- Tests use synthetic matrices, including off-main diagonals, boundary blocks, cancellations of duplicate sparse entries, static and dynamic selection, and exhaustive endpoint enumeration. They do not establish benchmark performance on the entire real-matrix corpus.
