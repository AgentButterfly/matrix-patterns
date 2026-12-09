# Combined periodicity benchmark and Streamlit dashboard

## Install

Extract this update into the root of `matrix-patterns`, keeping its `periodic_patterns/` directory structure. It adds `benchmark.py`, `dashboard.py`, and `tests/test_benchmark.py`. No existing periodicity code is replaced. Install the extra packages with:

```bash
python -m pip install -r requirements_benchmark.txt
```

## Collect results and launch

From the repository root:

```bash
python -m periodic_patterns.benchmark
python -m streamlit run periodic_patterns/dashboard.py
```

Open the local address displayed by Streamlit (normally http://localhost:8501). Keep that terminal running while using the dashboard. Ctrl+C stops the web server, not the saved experiments.

The default input is `results/matrices/`. For combined local and Colab results, copy or download the Colab result directory to your computer. It can stay separate:

```bash
python -m periodic_patterns.benchmark --roots results/matrices results/colab/matrices
```

Any number of input directories can be supplied; each is searched recursively for `run_*` directories. They may also be higher-level folders containing a `matrices/` directory. Do not copy different runs over each other. Quote paths containing spaces. For a different output location, use `--output-dir` with benchmark and `-- --benchmark-dir` with Streamlit. The default synthetic `toy` experiment is excluded; pass `--include-toy` to include it for a demonstration.

## Updating

Once new individual experiments have finished, rerun the benchmark command with the same roots, then press **Reload benchmark data** in the dashboard. No periodicity detection, matrix downloads or block screening are performed by either program. The existing individual results are read-only.

Each benchmark build creates a new `results/benchmark/snapshot_.../` directory. `manifest.json` points to the latest completed build. Within each snapshot, a configuration ID identifies separate tables for a particular combination of r_min, c_point, c_rule, c_hole, p_max and all directions. Previous snapshots are preserved. Source paths are absolute; rebuild after moving directories. `audit.csv` records excluded runs, duplicate results and incompatible partitions. Use the Overview page to examine it.

## Dashboard pages

- Overview: distinct matrices, tested (matrix,b) pairs, overall coverage and best direction.
- All experiments: master table, coverage range filters and individual experiment navigation.
- Coverage classification: pair-level distribution and matrix-level best observed distribution, counts, fractions, mean/min/max, and lists of matching experiments. Coverage bins are [0,30%), [30,60%), [60,90%), [90,100%]. Empty partitions have undefined coverage and appear separately. Fractions use the number of observations in the corresponding method and level as denominator, including undefined observations. In the matrix-level view, each matrix is counted once per method; all tied best sizes are listed, and the smallest size is the detail link. These are best observed results, not globally optimal sizes.
- Directional analysis: unweighted mean coverage, block-weighted mean coverage, direction wins and best direction by each criterion. Ties count for each winning direction.
- Directional complementarity: average exclusive membership fractions, average fraction covered in exactly two directions, average and maximum added coverage, ranked list, and cases where one direction covers the union. Older and newer category names are normalized using membership flags.
- Representation costs: mean/min/max relative savings, positive/negative combined saving counts, frequency of cheaper combined representations, total baseline and representation costs, strategy wins and ranked pairs. No weighted relative saving. Combined representation retains all independent rules; costs are position proxies, not full numerical storage or joint optimization.
- Algorithm comparison: paired exact/holes coverage, directional and combined costs and interval counts, sign counts, mean differences, rankings and identity-line coverage scatter. Differences are holes minus exact. Positive coverage or saving differences favor holes; positive cost differences mean holes costs more. No combined coverage-saving quadrant. The global coverage-class filter is deliberately disabled here to avoid selecting one method based on its outcome before pairing.
- Event contributions: pooled frequency-versus-coverage scatter per method, maximum event contribution, and individual ranked/cumulative contribution curves. Event frequency f = event occurrences / occupied blocks; coverage rho = covered event occurrences / event occurrences; contribution gamma = f*rho. Directional contributions have the same occupied-block denominator. Cumulative gamma ends at overall matrix coverage. No event coverage classes or k-theta analysis. A log-frequency option reveals rare events. Pooled scatter gives more points to partitions containing many events.
- Individual matrix explorer: select matrix, b, method; browse original matrix properties, summary, all events, sparse bitmaps and occurrence coordinates, selected intervals (filter by event/direction/period), periods and complementarity. Both versions of periods.csv are supported. Same-run comparison files are shown when available. Tables support sort and raw CSV download. Plotly figures have hover, zoom and PNG export via the toolbar. Raw CSV downloads retain fractions; UI tables show percentages (differences in percentage points). The source data remains unmodified.

## Output tables per configuration

`benchmark_information.csv`, `tested_pairs.csv`, `all_experiments.csv`, `matrix_summary.csv`, `coverage_classes.csv`, `matrix_coverage_classes.csv`, `coverage_statistics.csv`, `direction_summary.csv`, `complementarity_summary.csv`, `complementarity_categories.csv`, `all_complementarity.csv`, `additional_coverage_ranking.csv`, `cost_summary.csv`, `cost_ranking.csv`, `algorithm_comparison.csv`, `algorithm_comparison_summary.csv`, `all_events.csv`, `event_contribution_summary.csv`, `cumulative_event_contributions.csv` and `configuration.json`.

The master table and matrix summary contain coverage class and source paths, so the membership of each category can also be extracted directly from CSV. No Excel output, median, standard deviation, weighted cost savings, family-specific comparative tables, or block-size optimization statistics. Family is a filter/identifier only.

## Validation and conventions

- The collector works with the actual current `main.py` / `reporting.py` export schema, including the previous separate period_events.csv version. It checks files, counts, complementarity, coverage, cost sums and event/interval indices. In the absence of an explicit completion marker in existing exports, these checks detect common incomplete/corrupt exports, not all conceivable corruption. A complete method can be included even when its counterpart is incomplete. Missing methods are never treated as zero. Restricted alpha/line or direction-only diagnostic runs are excluded.
- Deduplication is per matrix, block size, algorithm and configuration, taking the latest complete run by run directory timestamp/name (path as deterministic tie-breaker). An audit warning is written if support partitions differ. This is not a checksum of original numerical matrix coefficients; it fingerprints the exported support partition, which is what the periodicity algorithms use. Matching methods are paired only if their support partition fingerprints agree. Windows/Linux JSON whitespace differences do not affect that fingerprint. Multiple configurations are never pooled.
- `best_representation` and cost winner counts consider row, column, diagonal and the current combined strategy as in the original reporter. They are not a search over all possible mixed directional rules. Cost/saving ties count for every winning strategy.
- Since manually chosen sizes are not uniform, pair-level averages weight a matrix with more tested sizes more heavily. Directional weighted coverage further weights by occupied block count. The secondary matrix classification partially addresses repeated sizes but is still based on manual selection.
- No real user matrix outputs were available to test here. The test suite creates actual synthetic exports using the unchanged solver and both reporting schemas. Streamlit was unavailable in the build environment; dashboard syntax and Plotly figures were checked, but the live web interface must be tested on your computer.

## Tests

```bash
python -m pytest periodic_patterns/tests -q
```
