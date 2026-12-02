# Additional BCS block-size and periodicity experiments

The input set contains four bundled mass matrices (`bcsstm01`, `bcsstm02`,
`bcsstm03`, `bcsstm22`) and three additional stiffness matrices
(`bcsstk02`, `bcsstk17`, `bcsstk18`). The earlier unbounded benchmark
included none of these seven matrices.

## Screening and selection

The initial analysis screened 76 pairs with the metrics from
`compare_block_sizes`. The five matrices of order at most 138 were screened at sizes
1, 2, 3, 4, 6, 8, 12, 14, 16, 20, 24 and 32. The two matrices of order above
10,000 were screened at sizes 8, 12, 16, 24, 32, 48, 64 and 96 to keep the
initial comparison tractable. Screening counts repetitions in the upper
block triangle, following the original script. The periodic comparison
mines the complete block grid.

The five smaller matrices were screened directly with
`compare_block_sizes` under Octave. For the two largest, the report uses
an independent sparse calculation of those metrics because the legacy
full sweeps were slow in Octave. The independent calculation matched
every column of the legacy screen on the five smaller matrices and in
direct spot checks on `bcsstk17` at size 96 and `bcsstk18` at size 64.

For each matrix, the periodic experiment takes the union of the finest
screened size, the two non-scalar sizes with the highest nonzero repeated
block counts for each grouping, and the largest size for each grouping
with at least three members in one repeat group. Ties in the ranking
favor the smaller size.

| Matrix | Sizes selected |
| --- | --- |
| `bcsstk02` | 1, 2, 3, 32 |
| `bcsstk17` | 8, 12, 96 |
| `bcsstk18` | 8, 12, 64 |
| `bcsstm01` | 1, 2, 4, 6, 12 |
| `bcsstm02` | 1, 2, 3, 20 |
| `bcsstm03` | 1, 2, 3, 4, 12 |
| `bcsstm22` | 1, 2, 3, 32 |

[Full block-size screen](../results/bcs_block_size_screening.csv)

## Periodic comparison

Both algorithms run on rows, columns and signed diagonals for each
selected size and each block grouping. `Grouping='support'` groups blocks
with equal shape and nonzero positions. `Grouping='exact'` also requires
identical coefficient values at those positions. The CSV's `holes_*` and
`exact_*` columns denote the interval algorithms within either grouping.

The period cap is the maximum of `holes_max_selected_period` and
`exact_max_selected_period` in the previous unbounded CSV. It is **348**
in block units. The algorithms still generate periods from the scan
sequences. Both groupings use point and hole costs of 1, a minimum of
three occurrences, and separate runs at rule costs 5 and 2. The second
setting exposes small repeat groups with three to five occurrences.
The report has 336 rows for 28 selected pairs, two groupings, three
directions and two rule costs. Each row reports both algorithms.

[Full periodic comparison](../results/bcs_periodic_grouping_comparison.csv)

## What the two groupings distinguish

- With a rule cost of 5 on `bcsstk02` at size 2, the row or column scans
  cover all 1,089 occupied blocks under support equality. Exact block
  equality has 60 blocks in repeat groups across the grid, and neither
  algorithm selects a rule.
- At size 8 on the diagonals of `bcsstk17`, the support runs cover 2,398
  blocks with holes and 1,712 with exact intervals at rule cost 5. The
  selected periods reach 126 and 201, respectively. Neither interval
  algorithm selects any exactly equal blocks at either rule cost.
- On `bcsstm22` at size 3, both algorithms cover all 46 blocks on the
  main diagonal under support equality. Under exact block equality, they
  both cover 12 blocks at the same rule cost of 5.
- On `bcsstm02` at size 3, 20 of the 22 blocks occur in exact repeat groups,
  yet the exact-interval miner generates zero candidates in exact block
  grouping. These repeats never reach three occurrences in a sequence.

## Reproduce

From the repository root in MATLAB, or in Octave with Tablicious loaded

```matlab
addpath('scripts');
test_periodic_supports;
compare_bcs_block_groupings( ...
    fullfile(tempdir, 'bcs_block_size_screening.csv'), ...
    fullfile(tempdir, 'bcs_periodic_grouping_comparison.csv'), ...
    '/workspace/bcs-data');
```

Omit the third argument to reproduce the four bundled mass matrices.
The three additional inputs are available in `/workspace/bcs-data`
in this environment. Their decoded sparse matrices matched independent
copies entry for entry, including coefficients and sparsity. The hashes
identify the exact input files in this run.

| Input | Order | Nonzero entries | SHA-256 | Sources |
| --- | ---: | ---: | --- | --- |
| `bcsstk02.mtx` | 66 | 4,356 | `4f2cd19660ae1d87ef3a4be405268e785713229d66bac2e775589058c520bee9` | [Input](https://raw.githubusercontent.com/luise-haller/sparse-linear-solver-optimization/790e2eccb8589ba034f82edb5316679676980671/matrices/bcsstk02.mtx), [cross-check](https://raw.githubusercontent.com/rezochika/SecularLab/a0a3d23ce76790c0f13fa22055f7c087f62262c2/matrices/oilrig/bcsstk02.mtx) |
| `bcsstk17.mtx` | 10,974 | 428,650 | `bf393b1dbcacca53a9f38ff6d9c33d2c20dcc0614774a2b548d18f29f610000f` | [Input](https://raw.githubusercontent.com/Jie211/solver_python/68feda1d9b7bb647cbda39376995f7f49bbba746/matrix/bcsstk17.mtx), [cross-check](https://raw.githubusercontent.com/slafi/SparseMatrixReorderingUsingRCMAlgorithm/4fddf4da733c6746cd1d4eb63bf778df4a7e491c/data/NIST/bcsstk17.mtx) |
| `bcsstk18.mtx` | 11,948 | 149,090 | `87bb52efd8390708d15237269b2a914e751d1e8a4fb4b8906f1158165a823311` | [Input](https://raw.githubusercontent.com/treid5/BayesCGKrylovPrior/b382ee790ad37bfd00a801b133b2814b4e78af50/Matrices/bcsstk18.mtx), [cross-check](https://raw.githubusercontent.com/slafi/SparseMatrixReorderingUsingRCMAlgorithm/4fddf4da733c6746cd1d4eb63bf778df4a7e491c/data/NIST/bcsstk18.mtx) |
