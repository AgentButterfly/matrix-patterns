# Sparse matrix patterns — research methodology and algorithms

**Research notebook / implementation reference — 2 December 2026**  
Repository: [AgentButterfly/matrix-patterns](https://github.com/AgentButterfly/matrix-patterns)  
Implementation snapshot: [`periodic-coverage`, commit `f7b4a93946e27ecc04691759665176efd2332d09`](https://github.com/AgentButterfly/matrix-patterns/tree/f7b4a93946e27ecc04691759665176efd2332d09).

This document records the mathematical motivation, data structures, candidate generation, selection objectives, actual algorithms, implementation choices and limitations of our sparse-matrix structural analysis. It is intended as a source for writing a future research report, rather than as a claim that the prototype is already a lossless compressor or an optimized SpMV implementation.

**Status convention:** Sections 1–9 describe the implemented block analysis and periodic interval methods, as inspected in the above branch and its documentation. Section 10 records the original literature-based motivation. Section 11 records theoretical extensions discussed in the research conversation, not established implementations or experimental results. The pseudocode is explanatory; the MATLAB source is authoritative for implementation details.

## Contents

1. Research objective and notation
2. Scalar bandwidth and near-band decomposition
3. Block partition and block-size exploration
4. Block identification and equality
5. Directional event distributions
6. Common periodic representation and cost model
7. Algorithm 1: exact intervals
8. Algorithm 2: intervals with holes
9. Experimental protocol, outputs, validation and reproduction
10. Relationship with Galbrun et al. and MDL
11. Proposed extensions: sequences, shared distributions and guided access
12. Research limitations and reporting checklist
13. Source map and bibliography

## 1. Research objective and notation

Let $A\in\mathbb R^{m\times n}$ be a sparse matrix. We seek structural regularities that can be exploited to represent its nonzero positions economically and potentially to organize sparse computations. The initial questions are:

- Which contiguous block sizes reveal a useful block structure?
- How many distinct local nonzero patterns occur at a given block size?
- Where do blocks of the same type occur in the block grid?
- Can their positions be described by a small number of exact periodic rules or periodic rules with exceptions?

We deliberately separate **local block support** (the nonzero positions inside a block) from **global block distribution** (the positions of occurrences of that support in the block grid). We also distinguish structural equality from numerical equality. There is no final criterion for the optimal block size, and the broader quantity $R_a$ has not been specified sufficiently to define or optimize it here.

Notation:

| Symbol | Meaning |
|---|---|
| $m,n$ | Matrix dimensions |
| $b$ | Nominal square block side length, in scalar entries |
| $M=\lceil m/b\rceil$, $N=\lceil n/b\rceil$ | Block grid dimensions |
| $(i,j)$ | Block coordinates (1-based), unless explicitly labeled scalar coordinates |
| $\alpha$ | Identifier of a block type |
| $G_\alpha$ | Set of block coordinates having type $\alpha$ |
| $T$ | Sorted distinct occurrence positions of one type on one scan line |
| $p$ | Positive integer period, measured in block steps |
| $t_0,t_1$ | First and last observed positions of an interval |
| $a$ | Residue class $t\bmod p$ (in $0,\ldots,p-1$) |
| $I(C)$ | Actual occurrences covered by rule $C$ |
| $H(C)$ | Missing theoretical positions (holes) of rule $C$ |
| $U$ | Set of currently uncovered actual occurrences |
| $c_p,c_r,c_h$ | Point, rule and hole costs (not necessarily bits) |
| $\ell$ | Minimum number of actual occurrences per candidate |

The legacy structural screen assumes a real symmetric square matrix. The later periodic grouping function operates on numeric or logical matrices and supports rectangular grids. All implemented scans use original indexing, without a permutation or reordering.

## 2. Scalar bandwidth and near-band decomposition

Source: `scripts/analyze_bandwidth.m`, `scripts/split_near_band.m`.

For every scalar nonzero $(u,v)$, define its signed diagonal offset $d=v-u$. The scalar half-bandwidth is

$$h=\max_{A_{uv}\ne0}|v-u|.$$

For an empty matrix, the implementation returns $h=0$. Count the nonzeros at each signed offset. This describes the exact distribution around the diagonal, including long-range entries which can make the maximum bandwidth misleading as a summary of the main structure.

For any integer $w\ge0$, split the matrix exactly into

$$B_w(u,v)=\begin{cases}A_{uv}&|u-v|\le w,\\0&\text{otherwise},\end{cases}\qquad E_w=A-B_w.$$

The two parts have disjoint support and $A=B_w+E_w$. The retained nonzero fraction is $\operatorname{nnz}(B_w)/\operatorname{nnz}(A)$ when the denominator is nonzero. The remainder contains exceptional far-from-diagonal entries; this is a structural split, not an approximation unless one deliberately drops the remainder.

The default bandwidth candidates include 0,1,2,3,4,6,8,12,16,24,32,64, the maximum bandwidth, and empirical 90%, 95%, 99% distance ranks (ceil of the corresponding fraction times the nonzero count). The candidates are capped at the actual bandwidth and deduplicated. User-specified widths can also be supplied. The analysis uses sparse nonzero coordinates rather than a dense copy.

## 3. Block partition and block-size exploration

### 3.1 Mapping scalar entries into blocks

For a scalar nonzero $(u,v)$ in MATLAB's 1-based indexing,

$$i=1+\left\lfloor\frac{u-1}{b}\right\rfloor,\quad j=1+\left\lfloor\frac{v-1}{b}\right\rfloor,$$
$$x=1+((u-1)\bmod b),\quad y=1+((v-1)\bmod b).$$

Here $(x,y)$ is its local coordinate in block $(i,j)$. The inverse is $u=(i-1)b+x$, $v=(j-1)b+y$.

Boundary blocks are **not padded**. Their actual height and width are

$$h_i=\min(b,m-(i-1)b),\quad w_j=\min(b,n-(j-1)b).$$

The actual shape is part of every equality signature. Thus a partial edge block cannot accidentally match a full block with the same listed local nonzeros.

Build a sparse block count matrix $K$ by accumulating one count at $(i,j)$ for every scalar nonzero assigned to it. The occupancy matrix is $O_{ij}=\mathbf1[K_{ij}>0]$. Empty blocks are excluded from the event dictionary but their coordinates remain part of the scan domain. This is crucial: dropping empty positions and renumbering occupied blocks would create fictitious adjacency and periodicity.

### 3.2 Block bandwidth

$$h_b=\max_{O_{ij}=1}|i-j|.$$

The code declares the matrix block-tridiagonal when $h_b\le1$ (including block-diagonal cases). For an empty grid use zero. If $b\ge h$ and $b>0$, then every scalar nonzero lies within the same or an adjacent block row/column: $|u-v|\le b$ implies $|\lfloor(u-1)/b\rfloor-\lfloor(v-1)/b\rfloor|\le1$. Therefore $b\ge h$ is a sufficient condition for block tridiagonality. It is not necessary; smaller sizes can also satisfy it depending on alignment.

**Research design choice:** screen intermediate candidate sizes, including odd sizes when relevant, rather than assume that the smallest sufficient bound or the largest block is best. No monotonicity of the observed block-half-bandwidth as $b$ changes is assumed for arbitrary alignments.

### 3.3 Legacy screening metrics

`analyze_blocks(A,b)` returns full-grid occupancy and bandwidth but compares repeated supports, equal values and transpose relationships only in the **upper block triangle including its diagonal**. This avoids counting trivial mirrored pairs of symmetric matrices. `compare_block_sizes(A,blockSizes)` calls this routine for each distinct requested size, in stable order, and reports:

| Column | Meaning |
|---|---|
| BlockSize | Nominal side length $b$ |
| NonzeroBlocks / TotalBlocks | Occupied / possible blocks in full grid |
| UpperNonzeroBlocks / UpperTotalBlocks | Occupied / possible blocks in upper triangle |
| BlockHalfBandwidth | $h_b$ |
| BlockTridiagonal | $h_b\le1$ |
| DistinctSupports | Distinct upper-triangle support signatures |
| BlocksInRepeatedSupports | All upper-triangle members of groups with at least two blocks |
| DistinctExactBlocks | Distinct upper-triangle numerical signatures |
| BlocksInExactRepeats | All members of numerical groups with at least two blocks |
| TransposePairs | Number of unordered pairs of distinct upper-triangle blocks related by numerical transpose |

A group of size $g$ contributes $g$ repeated members, not $g-1$. Neither the number of repeated members nor the number of types proves periodicity.

### 3.4 Transpose relationships

For a real matrix, construct the transpose signature of each numerical block by swapping local row and column coordinates, swapping its shape, and resorting coordinates and associated values. Group signatures first, then compare each group with its transpose key. If different groups of sizes $g,h$ are transpose partners, their contribution is $gh$. If a group is self-transpose, its contribution is $g(g-1)/2$. Mark both keys visited to avoid double counting. This avoids explicitly generating all pairs. The diagonal block itself is not counted as a pair with itself.

### 3.5 Complexity and scope

Sparse coordinate extraction and accumulation avoid dense $mn$ storage. Signature construction operates on occupied blocks and their actual nonzeros. Sorting $z=\operatorname{nnz}(A)$ coordinate records has a conventional comparison-sort upper bound $O(z\log z)$; actual MATLAB grouping and string costs depend on data and implementation. Repetition and transpose counts from this legacy screen must not be directly compared with full-grid periodic coverage without reconciling the domains.

## 4. Block identification and equality

Source: `scripts/analyze_blocks.m` (legacy screen), `scripts/private/periodic_support_groups.m` (periodic experiments).

### 4.1 Support equality

Define the support of a block $B$ of actual shape $(h,w)$ as

$$\mathcal S(B)=\{(x,y):B_{xy}\ne0\}.$$

Two blocks are structurally equal if their shapes and support sets agree. Equivalently, one can associate a binary bitmap with the block. The periodic implementation encodes this bitmap **sparsely**, as a sorted list of 1-based row-major set-bit indices

$$k=(x-1)w+y.$$

For example, the block `[[a,0],[c,d]]` with nonzero $a,c,d$ has shape `(2,2)` and indices `[1,3,4]`; its support key is the serialized list `2,2,1,3,4,`. The nonzero values are irrelevant in support mode. This is not a fixed-width machine-word mask, and avoids limits such as $b^2\le64$.

### 4.2 Numerical equality

The second grouping mode requires the same shape, support and exact stored coefficients in the canonical local order. The periodic code serializes coefficient bytes in hexadecimal (real component and imaginary component where applicable) at input precision, normalizing signed zeros. It does not use a numerical tolerance. The legacy screen instead converts values to double and uses `num2hex` for real and imaginary parts. For the real double-valued matrices of the experiments, these are compatible intended notions of equality; do not assume identical behavior for all possible numeric classes or unusual values.

Example: `[[1,0],[2,3]]` and `[[7,0],[8,9]]` have the same support, but not the same numerical signature.

### 4.3 Group construction (periodic implementation)

```text
INPUT A, b, grouping in {support, exact}
extract nonzero scalar coordinates (and coefficients if exact)
map each scalar coordinate to (block_i, block_j, local_x, local_y)
sort records lexicographically by these four indices
split sorted records whenever block_i or block_j changes
for each occupied block:
    compute actual shape (h,w)
    create key from shape and sorted row-major set-bit indices
    if exact: append canonical serialized coefficient bytes
assign equal keys the same integer group identifier using unique()
for each group:
    retain shape, sparse logical bitmap of representative,
    and positions of all member blocks
return groups, [group_id, block_i, block_j] table, grid size
```

Group identifiers are meaningful within the corresponding matrix, block size and grouping only. They are not universal identifiers across sizes or matrices. Even singleton types are retained; they can be residual events. The dictionary and numerical payload are not charged by the current positional cost model.

## 5. Directional event distributions

Source: `scripts/private/mine_periodic_supports.m`, `scripts/export_periodic_coverage.m`.

Given one type $\alpha$ and its coordinate set $G_\alpha$, create independent integer occurrence lists for each direction and each line. These are sets of positions of that particular type, not a renumbered list of all occupied blocks.

| Direction | Fixed line identifier | Variable position $t$ | Inverse mapping | Valid bounds |
|---|---|---|---|---|
| Row | $i=i_0$ | $j$ | $(i_0,t)$ | $1\le t\le N$ |
| Column | $j=j_0$ | $i$ | $(t,j_0)$ | $1\le t\le M$ |
| Diagonal | $d=j-i$ | $i$ | $(t,t+d)$ | $\max(1,1-d)\le t\le\min(M,N-d)$ |

For each occupied block, construct `[group,line,t]` using the relevant mapping, sort lexicographically, and split whenever group or line changes. The resulting $T=(t_1<\cdots<t_s)$ contains each occurrence once. Scans with no events are implicit.

Diagonal offsets range from $1-M$ to $N-1$. The miner examines **all occupied parallel diagonals**, not merely the main diagonal ($d=0$). Anti-diagonals ($i+j$ fixed) and arbitrary translation directions are not implemented. A period $p$ represents a displacement $bp$ in the original scalar grid along the varying coordinate(s), not the diagonal offset itself.

Example: type $\alpha$ occurs at $(2,5),(4,7),(6,9)$. It gives a diagonal scan $d=3$, $T=\{2,4,6\}$, period 2. The row scan and column scan may each see only singletons. Each block appears in all three families; coverage across families must not be summed.

The solvers also accept a standalone list of positive scan indices through `greedy_periodic_exact` or `greedy_periodic_with_holes`; the sequence-input helper validates integer bounds and sorts/deduplicates the positions.

## 6. Common periodic representation and cost model

### 6.1 Rule semantics

For a candidate with positive integer period $p$, first and last actual hits $t_0,t_1$ in the same congruence class, define the full arithmetic progression

$$P(C)=\{t_0+kp: k=0,\ldots,(t_1-t_0)/p\}.$$

Its residue is $a=t_0\bmod p$. Define actual hits and holes by

$$I(C)=P(C)\cap T,\qquad H(C)=P(C)\setminus T.$$

An exact interval satisfies $H(C)=\varnothing$. A holes interval may have missing steps, but both endpoints are actual hits. A hole can be an empty block or a block of a different type, not merely a physically empty matrix block. Holes do not mean that other types are deleted. The rule only represents occurrences of its own type.

The implementation's `repetitions` field counts actual hits $|I(C)|$; the exporter calls $|P(C)|=|I(C)|+|H(C)|$ `span_slots`. Distinguish these in writing. The period is the prescribed spacing of ideal slots, not necessarily every adjacent gap in the observed positions in the holes method.

### 6.2 Objective

For candidate collection $\mathcal C$, let its union of actual coverage be $V(\mathcal C)=\bigcup_{C\in\mathcal C} I(C)$ and residual set $R=T\setminus V(\mathcal C)$. The implemented provisional objective is

$$F(\mathcal C;T)=\sum_{C\in\mathcal C}\big(c_{\rm rule}(C)+c_h|H(C)|\big)+c_p|R|.$$

For exact intervals the hole term vanishes. The baseline uses only explicit positions: $F(\varnothing;T)=c_p|T|$. The costs in the experiments are **dimensionless proxy cost units**, not actual bits. Rule cost is constant in the reported runs. The exact solver permits a function of the candidate interval; the holes solver permits a function of the period only. This distinction matters for both optimality of endpoint search and maximal-run pruning.

### 6.3 Marginal gain and greedy selection

At each step let $U$ be the set not yet covered. Adding a rule changes the objective by

$$g(C\mid U)=c_p|I(C)\cap U|-c_{\rm rule}(C)-c_h|H(C)|.$$

Only newly covered actual hits earn a point saving. All holes are charged for the selected rule, even if another rule has a hole at the same coordinate. Overlap between selected rules is allowed; already covered actual hits are still valid hits, not holes, but earn zero marginal benefit.

```text
U := T; selected := []
repeat:
    find an eligible rule with maximum marginal gain relative to U
    if no strictly positive gain exists: stop
    append rule and record new occurrences, overlap, holes, costs and gain
    U := U \ I(rule)
return selected, U, total coverage, initial and final costs
```

The invariant is $T=U\,\dot\cup\,V(\mathcal C)$, and each accepted rule strictly lowers the objective. Since at least one new occurrence is removed in each iteration (nonnegative rule/hole costs), termination occurs after at most $|T|$ selections. The global optimum is not guaranteed: a locally profitable choice can interfere with other choices. This is a weighted coverage problem with costs; it is not solved by exhaustively enumerating all subsets of rules.

### 6.4 Shared constraints and period bounds

The defaults are `PointCost=1`, `RuleCost=5`, `MinRepetitions=3`, `MaxPeriod=Inf`; for holes, `HoleCost=1`, `PeriodStrategy='exhaustive'`.

If a rule must contain at least $\ell\ge2$ actual hits, then $\ell-1$ gaps within a residue class require at least $(\ell-1)p$ in total span. Therefore for a list of $s\ge\ell$ positions, no eligible rule can have

$$p>\left\lfloor\frac{t_s-t_1}{\ell-1}\right\rfloor.$$

Use the smaller of this bound and the configured maximum period. If $s<\ell$, no rule is possible. In the exact case with constant rule cost, positive initial gain requires $|I(C)|>c_r/c_p$. With point cost 1 and rule cost 5, at least 6 hits are necessary; at rule cost 2, at least 3. With holes, the requirement is stronger: $c_p|I(C)\cap U|>c_r+c_h|H(C)|$.

## 7. Algorithm 1 — Exact periodic intervals

**Implementation:** `scripts/greedy_periodic_exact.m` (one-dimensional API), `scripts/mine_periodic_supports_exact.m` (matrix API), `scripts/private/solve_periodic_exact.m`, `scripts/private/periodic_pair_periods.m`.

### 7.1 Conceptual principle

Given a type's observed positions $T$, detect finite arithmetic progressions completely contained in $T$. For a fixed period $p$, positions of the same residue modulo $p$ are potential members of the same progression. We need consecutive positions *within that residue class* whose gaps equal $p$. A gap greater than $p$ means a missing theoretical step and therefore breaks an exact interval.

Other types or other residues may occur between successive members; they do not break the rule. For example $T=\{1,2,5,6,9,10\}$ contains two period-4 exact runs, namely $\{1,5,9\}$ and $\{2,6,10\}$, even though no consecutive difference in the globally sorted $T$ equals 4.

### 7.2 Generating candidate periods

Any exact run of at least two occurrences has adjacent run members separated by exactly $p$. Thus the period belongs to the positive pair differences

$$D=\{t_j-t_i:1\le i<j\le s,\;t_j-t_i\le p_{\max}\}.$$

We do not need to examine every integer up to $p_{\max}$ for exact intervals. `periodic_pair_periods` processes the sorted list with a moving right pointer. For each left endpoint $i$, extend the right pointer while the difference stays within the cap. Mark all differences between this left endpoint and every eligible later point in a logical or sparse indicator vector. Return the marked differences in ascending order. The pointer only moves forward, but the code still enumerates all admissible pairs; worst-case time is quadratic in the number of occurrences. The indicator uses a dense logical vector when the cap is at most $10^6$, sparse storage otherwise.

### 7.3 Separating residue classes and maximal runs

For each candidate period $p$:

1. Compute $a_i=t_i\bmod p$ for each observed position.
2. Sort pairs `(residue, original sorted-position index)` lexicographically. Within a residue the positions remain ascending.
3. Insert a cut whenever adjacent residues differ or the gap between adjacent positions is not $p$.
4. Each resulting segment is a maximal exact arithmetic progression for this period. Retain the segment if its length is at least $\ell$.
5. Store `(period, residue, first, last, repetitions)`.

In MATLAB the cuts are `cuts = [0; find(breaks); numel(positions)]`, and `diff(cuts)` gives segment lengths. For an eligible segment number $q$, its first array index is `cuts(q)+1` and its last array index is `cuts(q+1)`.

**Example.** $T=\{1,2,5,6,9,10,14,17\}$, $p=4$, $\ell=3$.

- Residue 1: $1,5,9,17$. Gaps 4,4,8: split into $(1,5,9)$ and $(17)$.
- Residue 2: $2,6,10,14$. All gaps 4: keep $(2,6,10,14)$.
- The singleton at 17 is not eligible. The first run cannot be extended to 17 because 13 is missing.

Other periods are processed independently, so the same point can belong to multiple candidate runs.

### 7.4 Why retaining maximal intervals is enough under constant rule cost

Any exact interval for fixed $p$ is contained in a unique maximal run for its residue and containing segment. If a smaller run $C$ lies in a maximal run $C'$, then $I(C)\subseteq I(C')$. With no holes, a constant rule cost and unrestricted overlap,

$$g(C'\mid U)\ge g(C\mid U)$$

for every residual set $U$. Replacing a subinterval by the maximal interval cannot increase representation cost; it can only add valid coverage. Consequently the maximal-run candidate reduction does not discard an indispensable subinterval under these assumptions. It is not necessarily valid when the rule cost depends on interval length or endpoints, or when overlaps are prohibited. The code still uses maximal runs when a custom cost function is supplied; optimality claims must therefore be qualified for that option.

### 7.5 Candidate membership and greedy selection

First calculate the cost of each candidate. The code retains the complete candidate list in `result.candidates` even for candidates that are initially unprofitable. It filters the active selection list by $c_p r>c_{\rm rule}$. Such pruning is safe since coverage gains can only decrease as the residual set shrinks, and candidate costs do not change.

For the remaining candidates build a sparse incidence matrix $W$ whose rows are the $s$ observed positions and columns are the active candidates. Set $W_{ij}=1$ if observed point $t_i$ belongs to candidate $C_j$ and 0 otherwise. The implementation expands each run's arithmetic progression and uses `ismember` to map theoretical slots to indices in the original sorted list. Exactness guarantees that every expanded slot is present.

Let $u\in\{0,1\}^s$ be the residual indicator ($u_i=1$ means still uncovered). The vector of marginal gains is

$$\boldsymbol g=c_p W^\top u-\boldsymbol c_{\rm rule}.$$

Choose the candidate of maximum gain (the first maximum in the array on ties), record its entire hit list, new hits, previously covered hits, and gain, and mark every member as covered. Recompute the gains until the maximum is nonpositive. The implementation does not need to delete the selected column: after its hits are covered it cannot have a positive gain again.

```text
exact(T, p_cap, ell, cp, rule_cost):
    candidates = []
    for p in positive_pair_differences(T, p_cap):
        order T by (t mod p, t)
        split at residue changes or gaps != p
        for run in maximal segments of length >= ell:
            store p, residue, first, last, count and cost
    active = candidates with cp * count > cost
    W = sparse hit incidence matrix of active candidates
    u = all-ones vector indexed by T
    selected = []
    while at least one uncovered point exists:
        gains = cp * transpose(W) * u - active_costs
        if gains empty or maximum(gains) <= 0: break
        k = first index attaining max(gains)
        hits = row indices in W[:, k]
        record candidate and partition hits by u
        append record; u[hits] = 0
    return selected, T[u == 1], candidates, objective summary
```

### 7.6 Worked selection example

Let $T=\{1,2,3,5,7,9,11\}$, $\ell=3$, $c_p=1$, $c_r=2$.

- At period 2 the odd run is $C_1=\{1,3,5,7,9,11\}$, gain $6-2=4$.
- At period 1 the initial run is $C_2=\{1,2,3\}$, gain $3-2=1$.
- Period 4 includes $C_3=\{1,5,9\}$ and $C_4=\{3,7,11\}$, gain 1 each.
- The greedy method selects $C_1$ first. $C_2$ now covers only one new point, namely 2, and has gain $1-2=-1$; the period-4 candidates cover no new points.
- The algorithm stops, leaving residual $\{2\}$. Initial cost 7; final cost $2+1=3$; gain 4; coverage $6/7$.

This also illustrates why raw run length or frequency is not sufficient after the first selection: the marginal gain depends on uncovered points.

### 7.7 Complexity

Let $D$ be the number of candidate periods, $K$ the number of active maximal runs, $Z=\sum_{j=1}^K|I(C_j)|$ the number of incidence entries, and $L$ the number of selected rules. Pair enumeration costs up to $O(s^2)$, plus period indicator handling. Sorting by residue for each period costs approximately $O(Ds\log s)$ in a comparison-sort analysis. For a fixed period every point belongs to at most one retained maximal run, hence $Z\le Ds$. Sparse incidence storage is $O(Z+K+s)$, apart from candidate generation and temporary arrays. One greedy iteration costs approximately $O(Z+K+s)$ including the sparse product and maximum; $L\le s$. These are analytical upper bounds rather than measured MATLAB runtimes. The solver is greedy, not an exact global optimizer despite the word “exact” in its name.

## 8. Algorithm 2 — Periodic intervals with holes

**Implementation:** `scripts/greedy_periodic_with_holes.m`, `scripts/mine_periodic_supports_holes.m`, `scripts/private/solve_periodic_holes.m`.

### 8.1 Motivation and key difference from Algorithm 1

For an almost complete periodic progression it may be cheaper to encode one rule and a short list of missing slots than several separate exact runs. We retain a period and residue, but permit gaps that are multiples of the period. Every missing slot must be encoded as an exception. We want to select **both endpoints** according to the gain. The end of the interval is not prescribed in advance and a fixed repetition count is not an input. The number of actual hits and theoretical slots are consequences of the chosen endpoints.

The original discussion considered constructing a possible interval from each start. The implementation obtains the maximum gain over all start/end pairs in linear time per congruence class, using prefix sums and prefix minima instead of enumerating all endpoint pairs.

### 8.2 Candidate periods and congruence classes

The default period strategy is exhaustive: examine every integer $p\in\{1,\ldots,p_{\max}\}$. As before, group $T$ by residue modulo $p$, but do not split at gaps greater than $p$. All positions in the same class belong to a sorted list $x_1<\cdots<x_n$, with each gap a positive multiple of $p$.

The code tightens the search when the rule cost is constant. It sets $\ell'=\max(\ell,\lceil c_r/c_p\rceil)$ and caps $p$ using the total observed span divided by $\ell'-1$. Equality is kept in this prefilter; final acceptance still requires strictly positive gain. If the sequence has too few hits no classes are constructed. Classes smaller than $\ell'$ are discarded. When the rule cost is a function, it is evaluated once per period and must return a finite nonnegative scalar; endpoint-dependent costs are not supported by this solver.

There is an optional faster `PeriodStrategy='pair_differences'`. It is not equivalent to exhaustive search: for $T=\{1,7,13\}$ the period 3 has holes and is a valid candidate, but it does not occur as an observed pair difference. Period 6 does occur and may be cheaper in that example. The example establishes candidate omission, not necessarily a change in the selected solution. The published runs use exhaustive search for the holes method.

### 8.3 Hole count between two endpoints

For endpoint indices $i\le j$ in a single residue class, the candidate progression is

$$P_{ij}=\{x_i,x_i+p,\ldots,x_j\}.$$

All observed positions of this residue between the endpoints are actual hits. Thus

$$|P_{ij}|=1+\frac{x_j-x_i}{p},\qquad |I_{ij}|=j-i+1,$$

and

$$h(i,j)=\frac{x_j-x_i}{p}-(j-i).$$

Define a hole prefix array

$$H_j=\frac{x_j-x_1}{p}-(j-1),\quad H_1=0.$$

Then

$$\boxed{h(i,j)=H_j-H_i.}$$

The array is nondecreasing because $x_{k+1}-x_k\ge p$. This representation counts holes without expanding every theoretical slot, which is especially useful for long spans.

### 8.4 Counting marginal coverage using prefix sums

Let $u_k=1$ if occurrence $x_k$ is still uncovered and 0 if another selected rule already covers it. The observed points do not change during selection; only the residual indicators change.

Define weighted prefix sums

$$S_0=0,\qquad S_j=c_p\sum_{k=1}^j u_k.$$

For an interval $[x_i,x_j]$, the benefit from new actual hits is $S_j-S_{i-1}$. Its marginal gain is therefore

$$\boxed{g(i,j)=S_j-S_{i-1}-c_h(H_j-H_i)-c_r.}$$

The eligibility constraint is $j-i+1\ge\ell'$ (minimum total actual hits, not minimum number of new hits). Hits already covered are permitted as endpoints and within the interval, but have zero point benefit. They must not be reclassified as holes.

### 8.5 Derivation of the linear-time endpoint search

Rearrange the gain as

$$g(i,j)=(S_j-c_hH_j)-(S_{i-1}-c_hH_i)-c_r.$$

Define the right-end score and left-end cost

$$R_j=S_j-c_hH_j,\qquad L_i=S_{i-1}-c_hH_i.$$

For each possible right endpoint $j\ge\ell'$, the eligible left endpoints satisfy $1\le i\le j-\ell'+1$. Consequently

$$\max_i g(i,j)=R_j-\min_{1\le i\le j-\ell'+1}L_i-c_r.$$

If we scan right endpoints from left to right, the permitted set of starts only expands by one at each step. Maintain the smallest eligible $L_i$ and its index. This gives

$$\boxed{\max_{i,j:\,j-i+1\ge\ell'}g(i,j)
=\max_{j=\ell',\ldots,n}\left[R_j-\min_{1\le i\le j-\ell'+1}L_i-c_r\right].}$$

The implemented MATLAB helper `bestInterval` uses `cummin` to compute all eligible prefix minima (and their indices) and then `max` to obtain the best right endpoint. Its arrays are:

```matlab
points = [0; cumsum(uncovered)] * pointCost;
holeCosts = holeCost * holes; % holes here is the prefix array H
leftCosts = points(1:end-1) - holeCosts;
rightGains = points(2:end) - holeCosts;
[prefixMin, prefixes] = cummin(leftCosts(1:end-minimum+1));
[gain, idx] = max(rightGains(minimum:end) - prefixMin - ruleCost);
first = prefixes(idx);
last = idx + minimum - 1;
```

Observe the indexing difference: the MATLAB array `points(k)` corresponds to $S_{k-1}$. `rightGains(j)` uses $S_j$ and `leftCosts(i)` uses $S_{i-1}$. The first and last returned are indices into the congruence-class occurrence list, not physical block coordinates.

This solves the best eligible interval **exactly for a fixed period, residue class, current residual indicators, constant-per-period rule cost and linear per-hole cost**. It reduces $O(n^2)$ endpoint enumeration to $O(n)$ time and $O(n)$ workspace (a streaming implementation could maintain the prefix minimum with less extra state). This does not make the overall multiple-rule selection globally optimal.

### 8.6 Worked example of endpoint search

Let $T=(1,3,5,9,11,13,21)$, choose $p=2$ and the odd residue, $\ell=3$, $c_p=c_h=1$, $c_r=2$. All points are initially uncovered.

| $j$ | $x_j$ | $H_j$ | $S_{j-1}$ | $S_j$ | $L_j$ | $R_j$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 0 | 0 | 1 | 0 | 1 |
| 2 | 3 | 0 | 1 | 2 | 1 | 2 |
| 3 | 5 | 0 | 2 | 3 | 2 | 3 |
| 4 | 9 | 1 | 3 | 4 | 2 | 3 |
| 5 | 11 | 1 | 4 | 5 | 3 | 4 |
| 6 | 13 | 1 | 5 | 6 | 4 | 5 |
| 7 | 21 | 4 | 6 | 7 | 2 | 3 |

For eligible right endpoints 3 through 7 the prefix minimum left cost is 0, at $i=1$. The best gains are $1,1,2,3,1$ respectively. The maximum is 3, at $j=6$. The best interval in this class is $(1,3,5,7,9,11,13)$ with one hole, 7. It describes six hits for cost $2+1=3$. Extending it to 21 adds one hit but three extra holes (15,17,19), reducing gain. Thus extending an interval as far as possible is not always profitable.

This example illustrates the local class search only. The full solver compares it with other periods and classes before selecting a rule.

### 8.7 Recomputing the best interval after selection

The hole prefix depends only on the original positions and period, so it is constructed once. Residual indicators and point prefix sums depend on the previously selected rules and must be recomputed after each selection. Unlike the exact solver, the holes solver does **not** precompute or store every interval. It stores all eligible period/residue classes with their original-position indices, hole prefixes and period cost.

For each class, before running the endpoint optimization, apply the safe upper bound

$$g(i,j)\le c_p\sum_{k=1}^n u_k-c_r,$$

since an interval cannot cover more than every uncovered hit in its class and hole costs are nonnegative. If this upper bound does not exceed the best gain found in the current iteration, skip the class. In ties, the first winning class in search order remains the winner (`gain > bestGain`); within a class prefix minima and maximum favor the first eligible choices as documented by the code.

After selecting the best class and endpoints, reconstruct the actual occurrence list, explicitly enumerate the theoretical slots, and obtain holes using `setdiff`. Store first, last, period, residue, actual hit count, new hits, overlap, hole cost and gain. Mark the selected actual hits as covered; repeat. A selected rule is never selected again with positive gain because its entire actual cover is now marked.

```text
holes(T, cap, ell, cp, cr, ch, strategy):
    if cr is constant:
        ell = max(ell, ceil(cr / cp))
        tighten period bound using ell
    periods = 1..cap or observed pair differences
    classes = []
    for p in periods:
        split T into sorted residue classes modulo p
        for class x with length >= ell:
            H[j] = (x[j]-x[1])/p - (j-1)
            store p, original indices of x, H, cost(p)
    u = all-ones vector indexed by T
    selected = []
    repeat:
        best_gain = 0
        for class in classes:
            v = u[class.indices]
            if cp * sum(v) - class.cost <= best_gain: continue
            S = cp * prefix_sum(v), with S[0] = 0
            L[i] = S[i-1] - ch*H[i]
            R[j] = S[j] - ch*H[j]
            find max of R[j] - prefix_min(L, j-ell+1) - class.cost
            if strictly greater than best_gain:
                remember class and endpoint indices
        if best_gain <= 0: break
        reconstruct winning interval and hole list
        record entire cover, new cover, overlap and costs
        mark actual hits covered in u
    return selected, residual and cost summary
```

### 8.8 Complexity and trade-offs

Let $P$ denote the number of examined periods, at most the configured and data-derived cap; let $B=\sum_{\text{retained classes}}n_{class}$ be the total number of retained class memberships. Every point belongs to one residue class per period, so $B\le Ps$. Sorting for class construction costs about $O(Ps\log s)$; computing prefixes is linear in class memberships. Optional pair-difference generation incurs the pair-enumeration cost described earlier. With $L$ greedy iterations the repeated local searches cost $O(LB)$, plus class overhead and selected progression reconstruction. Storing all classes and prefixes costs $O(B)$ plus per-class metadata. Reconstructing selected hole lists requires work/storage proportional to the selected ideal slot counts; this can be significant for large sparse spans, especially if hole cost is zero. The $O(n)$ claim refers to one endpoint search, not the whole miner.

### 8.9 Relation between the exact and holes formulations

For fixed costs, minimum hits and the same period domain, the theoretical holes candidate family includes all exact intervals. Thus their globally minimized costs satisfy

$$F^*_{holes}\le F^*_{exact}.$$

However the implemented greedy algorithms can select different first rules and follow different residual trajectories. Their final costs need not obey that inequality. A more flexible candidate family can lead to worse greedy solutions. The exact method also keeps only maximal runs, which is justified for the constant-cost formulation but not for arbitrary endpoint-dependent costs. This distinction is essential when interpreting experiments.

A useful documented synthetic reference case is $T=\{1,\ldots,103\}\setminus\{21,42,63\}$ with period capped at 1, rule cost 5 and hole cost 1. There are 100 actual occurrences. The holes method can describe them with one rule and three holes at cost 8. The exact method uses four maximal runs at cost 20. Both cover 100%. This demonstrates that coverage alone is insufficient to evaluate representation efficiency.

## 9. Experimental protocol, outputs, validation and reproduction

### 9.1 Experimental batches

The `periodic-coverage` branch extends two earlier experiments. Its plan is generated by `scripts/generate_periodic_coverage_plan.py` from the checked-in `results/periodic_supports_comparison.csv` and `results/bcs_block_size_screening.csv`.

| Batch | Matrix–size pairs | Interpretation |
|---|---:|---|
| historical | 292 | Original 14-matrix unbounded comparison, plus numerical-equality grouping |
| bcs_selected | 28 | Previously selected pairs from the later BCS screen |
| bcs_screened | 48 | Remaining pairs from that screen, subsequently mined in the expanded report |
| Total | 368 | Distinct matrix–size pairs |

There are 445 cost settings, not 445 unique matrix–size pairs. The historical settings are inherited from the earlier CSV (including an extra rule-cost-2 experiment). All 76 later BCS pairs are run with rule costs 5 and 2. Each setting yields 12 records: 2 groupings × 2 interval algorithms × 3 scan families. Thus the direction report contains 5,340 records, including configurations yielding no rules.

All published runs use $c_p=1$, $c_h=1$, minimum 3 observed occurrences. Historical runs have no configured period cap (the data-derived cap remains finite); the later BCS experiments use 348, the maximum previously selected period in the historical benchmark. This is an empirical engineering cap, not a proof that larger periods cannot be useful. Compare batches with this difference in mind.

### 9.2 Additional BCS screening

The additional inputs are `bcsstk02`, `bcsstk17`, `bcsstk18`, `bcsstm01`, `bcsstm02`, `bcsstm03`, `bcsstm22`. Five smaller matrices are screened at sizes 1,2,3,4,6,8,12,14,16,20,24,32. The two large stiffness matrices are screened at sizes 8,12,16,24,32,48,64,96. The initial screen uses legacy upper-triangle repetition metrics and full-grid occupancy metrics. The large cases use an independent sparse calculation due to legacy Octave runtime; the repository documentation records matching checks on all five smaller matrices and spot checks at size 96 for `bcsstk17`, 64 for `bcsstk18`.

The initial periodic subset takes the union of: finest screened size; two non-scalar sizes with highest nonzero repeated-block counts under each grouping; largest size under each grouping containing a repeat group of at least three members. Ties favor smaller sizes. This is an exploratory sampling policy, not an optimal block-size ranking. The resulting 28 pairs are:

| Matrix | Initially selected sizes |
|---|---|
| bcsstk02 | 1, 2, 3, 32 |
| bcsstk17 | 8, 12, 96 |
| bcsstk18 | 8, 12, 64 |
| bcsstm01 | 1, 2, 4, 6, 12 |
| bcsstm02 | 1, 2, 3, 20 |
| bcsstm03 | 1, 2, 3, 4, 12 |
| bcsstm22 | 1, 2, 3, 32 |

The expanded coverage report also mines the other 48 initially screened pairs. Input provenance, SHA-256 checksums and commit-pinned external sources are recorded in `docs/bcs_block_groupings.md` and `scripts/fetch_bcs_stiffness_data.sh`.

### 9.3 Optimizations in the experiment exporter

`export_periodic_coverage.m` loads each matrix once per export job group. For each matrix and block size, it builds the dictionary and block-coordinate table once per grouping. It sorts directional event lists once per grouping and direction and reuses them across rule-cost settings and both solvers. It also computes occupied-block counts for every line, independent of event type.

For constant costs it skips a group/line sequence if the number of occurrences is below the minimum or if the maximum possible point saving does not exceed the rule cost. This is safe because no rule in that sequence can have positive initial marginal gain. For each remaining group/line sequence it applies both solvers with the effective period cap. It accumulates unique coverage, selected rule count, hole count and total rule/exception cost separately for each direction and method. The exporter writes two CSV files per worker (summary and selected rules). It retains zero-result direction summaries. Only selected rules are exported; the workbook is not a full inventory of all eligible periodicities.

### 9.4 Direction-level metrics

Let $N_o$ be the occupied block count for the whole grid and $N_c$ the count of distinct covered occupied blocks in one scan family. Then

$$N_r=N_o-N_c,\qquad \text{coverage}=N_c/N_o,$$
$$F=c_r n_{rules}+c_h n_{holes}+c_pN_r,$$
$$\text{relative cost reduction}=1-F/(c_p N_o).$$

When $N_o=0$, the exporter sets coverage to zero; relative reduction is undefined if baseline cost is zero. Each occupied block has exactly one type and belongs to exactly one line within a family, so summing unique coverage across types and lines in a **single** family is valid. Across families, the same coordinate can be covered multiple times. A zero coverage means no rule was selected under the cost, minimum-hit and period restrictions, not necessarily an absence of mathematical periodicity.

Other direction fields: `grid_blocks` includes all empty slots, `event_types_present` counts all dictionary types, `event_types_detected` counts types having at least one selected rule, `lines_with_rules` counts distinct lines with selected rules, `distinct_periods` counts selected period values, `max_selected_period` is the maximum selected period (zero when no rules are selected). Coverage is measured in occupied blocks, not scalar nonzeros, and not only in repeated-type blocks. A block-weighted average across matrices differs from an unweighted mean of per-matrix coverage ratios; state which is used.

### 9.5 Period-level metrics

For one experiment configuration and period $p$:

- `selected_rules`: number of chosen rules using period $p$.
- `actual_matches_with_overlap`: sum of actual hits of those rules, counting overlaps.
- `unique_matched_blocks`: union of their actual block coordinates, counted once within this period.
- `newly_covered_by_this_period`: sum of newly covered hits attributed to that period in each group's greedy selection order.
- `hole_slots`: number of holes across those rules, counted per rule.
- `detected_event_types`: number of types with selected rules of that period.
- `unique_match_percent`: unique matched blocks for this period divided by all occupied blocks in the direction.

The same block may contribute to `unique_matched_blocks` for multiple periods, so these counts are not additive across periods. The `newly_covered_by_this_period` counts are additive and sum to the direction-level coverage count. They depend on the greedy selection order; they are not an order-independent measure of a period's inherent importance.

### 9.6 Selected-rule fields and reconstruction

Every CSV row has the configuration identity (`batch,matrix,block_size,event_type,direction,method,point_cost,rule_cost,hole_cost,max_period`). A selected rule additionally records:

| Field | Meaning |
|---|---|
| line | Row/column index or signed diagonal offset |
| group_id | Type identifier within this matrix, size and grouping |
| rule_index | Selection order within this group and line |
| period | $p$ in block units |
| first_t, last_t | First and last actual hits |
| span_slots | Number of theoretical arithmetic progression positions |
| actual_occurrences | Actual hits (including overlap) |
| newly_covered | Hits uncovered before this selection |
| overlap_occurrences | Hits already covered by previous selected rules |
| hole_slots | Number of missing positions of this type |
| group_size | Total size of this block group in the full grid |
| event_occurrences_on_line | Number of occurrences of this type on the line |
| occupied_blocks_on_line | All occupied blocks on the line, irrespective of type |
| grid_slots_on_line | Number of possible block positions on the line |
| occupied_blocks_in_direction | Total occupied blocks in the grid |
| matched_t, hole_t | Space-separated scan positions of hits and holes |
| matched_blocks, hole_blocks | Space-separated `i:j` block coordinates (1-based) |

Reconstruction is `first_t:period:last_t` minus `hole_t`; apply the inverse coordinate mapping from Section 5. The union over selected rules plus residuals reconstructs the original type distribution. The workbook alone does not necessarily store all residual block positions or full type dictionary values, so it is an analysis report rather than a self-contained matrix codec.

### 9.7 Validation performed by the source code

The repository includes executable tests in `scripts/test_periodic_supports.m`. The tests cover:

- Period-1 data with three holes (cost 8 vs 20), expensive holes, empty distributions, zero-gain rejection and deduplication of unsorted standalone positions.
- A counterexample to the pair-difference heuristic: $T=\{1,5,11\}$, max period 2, rule cost 0.5 and hole cost 0.125. Exhaustive search selects period 2; no admissible observed pair differences exist, so the heuristic selects nothing.
- Overlapping rules: $T=\{1,2,3,4,5,8,11,14\}$, rule cost 2, cap 3. Period 1 then 3; second rule overlaps 2 and 5 but adds 8,11,14. Unique coverage 8, final cost 4.
- Periods beyond the old cap of 12, custom rule costs, edge-block shapes, rectangular matrices, both signed off-main diagonals, exact-value grouping versus support grouping, and a hole occupied by another type.
- All 256 subsets of positions 1–8: compare every holes greedy selection's marginal gain against exhaustive endpoint/period enumeration under varied costs and minimum hit counts. Assert no improving rule remains at termination.
- All 128 subsets of positions 1–7: compare exact maximal-run candidates against independent enumeration, and compare every selected rule's marginal gain with the maximum remaining candidate gain.

These are local selection/candidate correctness tests, not demonstrations of global optimality. The source of the tests has been inspected for this README; they have not been independently executed during its preparation.

The Python assembly script `scripts/assemble_periodic_coverage.py` independently reconstructs block signatures and coordinates from sparse source matrices (sums duplicate scalar entries, removes explicit zeros), then validates exported rules and statistics. It checks matching hits have identical signatures, holes do not have the relevant signature, coordinates and line bounds are valid, hits/holes partition the ideal progression, selection indices and overlap counts are correct, coverage and cost formulas agree, and observed configurations exactly match the plan. It aggregates period metrics and checks the written workbook row counts by reopening it. With `--check-benchmarks` it also compares matching summary fields against the two earlier committed result CSVs. This checks reported coverage and rule semantics; it does not prove that no better rule collection exists.

### 9.8 Reproduction commands

Use the inspected branch rather than `main` if it does not yet include these scripts. From a local clone, after saving unrelated changes:

```bash
git fetch origin
git switch periodic-coverage # if necessary: git switch --track origin/periodic-coverage
```

Run the unit tests in MATLAB or GNU Octave:

```matlab
addpath('scripts');
test_periodic_supports;
T = setdiff(1:103, [21 42 63]);
E = greedy_periodic_exact(T, [1 103], 'MaxPeriod', 1);
H = greedy_periodic_with_holes(T, [1 103], 'MaxPeriod', 1);
A = read_matrix_market(fullfile('data','raw','HB','bcsstk14.mtx'));
opts = {'PointCost',1,'RuleCost',5,'MinRepetitions',3};
E = mine_periodic_supports_exact(A,2,opts{:},'Grouping','support');
H = mine_periodic_supports_holes(A,2,opts{:},'Grouping','support','HoleCost',1);
```

To reproduce the coverage workbook, use Python 3.10+ with NumPy, SciPy and openpyxl, and `octave-cli` on PATH (or set `OCTAVE_CLI`); the shell commands require curl and sha256sum. The legacy block-size screen may also require the Tablicious package under Octave. The documented workflow from the repository root is:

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

The runner's last argument is the worker count. Use a fresh run directory. For a small reproduction, append `--matrix bcsstm22 --block-size 3` to plan generation, and omit `--check-benchmarks` during assembly (full benchmark scope is required by that flag). Output files: `periodic_coverage.xlsx`, `direction_summary.csv`, `period_summary.csv`, `selected_rules.csv`. For MATLAB, call `export_periodic_coverage(planPath,outputPrefix,stiffnessData)` in place of the Octave runner, then assemble with Python. See `docs/periodic_coverage.md` for exact environment setup and additional screening commands.

For legacy structural analysis, edit matrix name, block-size list and optional band candidates in `scripts/run_pattern_analysis.m`. This writes `analysis.mat`, diagonal offset and candidate-band CSVs, block-size CSVs, block reports and sparsity plots. Its MAT and visualization calls target MATLAB; Octave compatibility is not universal across the legacy plotting workflow.

## 10. Original research inspiration: periodic pattern mining with MDL

The initial literature direction was Esther Galbrun et al., *Mining Periodic Patterns with a MDL Criterion*, arXiv:1807.01706 (2018). The original handoff `RESEARCH_HANDOFF_CODEX.md` proposed adapting the paper's event-time model to matrix block types and scan positions. The correspondence is event → block type, timestamp → block coordinate along a line, period → block step, repeated event → repeated support or exact block. The original paper also permits temporal shift corrections: for $C=(\alpha,r,p,\tau,E)$ with $E=(e_1,\ldots,e_{r-1})$, positions satisfy

$$t_1=\tau,\qquad t_{k+1}=t_k+p+e_k.$$

A shift correction changes the spacing between successive represented actual events. Our implemented hole model instead fixes an ideal arithmetic progression and explicitly excludes missing slots. These are different exception semantics. The paper's MDL code lengths account for event frequencies, time ranges, periods, start positions and shift corrections under a specific coding model. The handoff includes those formulas and proposed using them in an earlier prototype; the inspected production interval solvers do **not** implement those logarithmic code lengths. They use the simpler cost objective in Section 6.

The paper's horizontal combination joins previously discovered periodic event patterns into composite patterns, while vertical combination builds nested periodicity. This inspired our discussion of sequences, but neither tree-pattern mining nor arbitrary shift corrections is part of the inspected interval algorithms. Do not write that we implemented the full Galbrun et al. algorithm or that the results are an MDL bit count. The current methods are inspired by periodic pattern compression and use a provisional rule/exception/residual objective. The exact literature formulas should be checked against the paper itself before quoting them in a manuscript; this README is based on the implementation and the existing research handoff, not a new paper review.

## 11. Proposed extensions — research discussion, not implemented in the inspected solvers

### 11.1 Composite blocks without recomputing support bitmaps

Fix a row or column and let $M(t)$ be the dictionary ID of the block at physical position $t$. An empty slot needs a special identifier if it participates in a motif; it must not be silently skipped. A contiguous horizontal sequence $Q=(A_1,\ldots,A_k)$ represents a block of nominal dimensions $b\times kb$ (vertical: $kb\times b$). An ordered tuple of the original IDs plus orientation identifies the composite support, provided each ID includes actual shape and the block alignment is unchanged. No rereading of scalar entries is required. Boundary shapes need to be respected.

Unlike changing the partition to larger nonoverlapping blocks, sliding windows at every block-grid starting position preserve all alignments. For example `A B C A B D A B` contains `AB` at positions 1,4,7. A nonoverlapping pair partition detects it only at 1 and 7 (the occurrence at 4 straddles the partition boundary). A sliding window detects all three, and can group each tuple into a distribution of starting positions for our existing interval solvers.

### 11.2 Shifted set intersection

For existing distributions $I_A=\{t:M(t)=A\}$, $I_B=\{t:M(t)=B\}$, the adjacent-pair starting positions are exactly

$$I_{AB}=I_A\cap(I_B-1).$$

More generally,

$$I_Q=\bigcap_{j=1}^k(I_{A_j}-(j-1)).$$

For a fixed relative-offset configuration with offsets $d_j$, replace $j-1$ with $d_j$. Intersect only positions from the same scan line; preserve bounds. Sorted-list intersections take linear time in the lengths of the two input lists. To discover all adjacent pairs, one sparse coordinate dictionary traversal with an adjacent-neighbor lookup per occupied block may be preferable to testing all possible pairs of type IDs. Do not enumerate empty grid cells unnecessarily. An extension of a motif cannot gain occurrence positions: $I_{QA}\subseteq I_Q$, so frequency thresholds allow pruning. For selecting overlapping motif occurrences a separate cover policy is needed, particularly if repeated symbols cause two occurrences to share the same physical block.

### 11.3 Periodicity-guided access and its limitations

If a previously detected **exact** cycle of $A$ is $t_i=\tau+ip$ for $0\le i<r$, access the IDs at $t_i+1$ to form a sampled neighbor sequence $S_i=M(t_i+1)$. Out-of-bounds positions must be excluded without collapsing indices. If an event $B$ has an exact progression in the sampled index domain at $s,s+q,\ldots,s+(r'-1)q$, then $AB$ has a progression in original coordinates with

$$\tau_{AB}=\tau+ps,\qquad p_{AB}=pq,\qquad r_{AB}=r'.$$

The idea can be extended to $Q$ of length $k$ by looking at $M(t_i+k)$. Along one exact-cycle expansion branch, period can only stay the same or become a multiple of the previous period and occurrence count cannot increase. If there are holes, a sample must retain the ideal step indices, marking unavailable/invalid starts, or use original-coordinate lists; compressing the sampled indices would create false periodicities.

This guided search is incomplete if we use only previously **selected** rules rather than all occurrence positions. A composite cycle may use points from different selected rules or residuals. For example $I_A=\{1,3,5,8,11,15,20,22\}$ and $I_B=\{2,9,16,23\}$ imply $I_{AB}=\{1,8,15,22\}$, an exact period-7 cycle, even if the chosen encoding of $A$ does not retain that progression. Guided candidate generation could be followed by full shifted-intersection validation; the latter does not require the prior selection to be exhaustive.

### 11.4 Combining exact cycles algebraically (considered, not prioritized)

For two finite arithmetic progressions $J_A,J_B$ with periods $p_A,p_B$ and starting positions $\tau_A,\tau_B$, we seek starts $t\in J_A\cap(J_B-d)$ at fixed relative offset $d$. Solve

$$t\equiv\tau_A\pmod{p_A},\qquad t\equiv\tau_B-d\pmod{p_B}.$$

The generalized Chinese remainder theorem states that the infinite congruence system has a solution if and only if $\gcd(p_A,p_B)$ divides $\tau_B-d-\tau_A$. If compatible, the common positions lie in one residue modulo $\operatorname{lcm}(p_A,p_B)$. Intersect that congruence class with the finite bounds $[\max(\tau_A,\tau_B-d),\min(e_A,e_B-d)]$, where $e_A,e_B$ are the respective last actual hits. Retain the progression only if it contains enough hits. In the equal-period case the lower bound is itself a compatible start, and the number of hits is $1+\lfloor(\min(e_A,e_B-d)-\max(\tau_A,\tau_B-d))/p\rfloor$ if nonnegative span exists. This requires only arithmetic on rule parameters for equal periods. It is not complete if the input cycle lists omit relevant positions or subcycles. The research discussion preferred retaining our existing interval solver over implementing a separate cycle-combination miner.

### 11.5 Why detecting periodic sequences is not automatically useful

Suppose $Q=(A_1,\ldots,A_k)$ has periodic starts $J=\{\tau+ip:0\le i<r\}$. Then for every constituent,

$$J+(j-1)\subseteq I_{A_j}.$$

Therefore a periodic sequence necessarily induces the same exact periodic progression (as a subset) in each constituent distribution. If candidate generation is exhaustive in the relevant period/minimum-hit domain, it already identifies a maximal run containing that progression for each constituent. The sequence introduces a *relationship between distributions*, not a fundamentally new periodic progression. The selected greedy rules may not include those subprogressions. One must not confuse candidate existence with selection.

For example $I_A=\{1,3,5,7,9,11\}$ and $I_B=\{2,6,10\}$ yield $I_{AB}=\{1,5,9\}$ at period 4. Independent representation may already use two rules: $A$ period 2 and $B$ period 4. Replacing them by $AB$ period 4 and a residual $A$ period 4 still uses two rules, possibly with more motif metadata. There is no automatic advantage.

### 11.6 The actual potential additional redundancy

The stronger case is when distributions share relative positions but are not individually cheap to represent by periods. For example

$$I_A=\{1,8,19,32,51\},\quad I_B=I_A+1,\quad I_C=I_A+2.$$

We can store a shared distribution and the motif $(A,B,C)$ rather than three copies of positional information, even if the starts are irregular. Likewise identical hole masks can be shared. Adjacency is not essential for metadata compression: a fixed-offset configuration $((A,0),(B,4))$ may be equally useful.

Let $F(T)$ denote the cost returned by our distribution solver (not necessarily the global minimum). For distinct types $A,B$ and an adjacent pair whose starts $J\subseteq I_A\cap(I_B-1)$ have been chosen, compare

$$C_{before}=F(I_A)+F(I_B),$$
$$C_{after}=c_{def}(AB)+F(J)+F(I_A\setminus J)+F(I_B\setminus(J+1)).$$

Only retain a combination when the actual modeled cost decreases. A realistic model needs a consistent charge for motif definitions, type references, rule metadata and residual coding. The formula is a proposed objective, not yet validated experimentally. For identical types or overlapping motifs, use the union of physical coordinates per type to define residuals and prevent repeated coverage credit.

Two correlation ratios, $|J|/|I_A|$ and $|J|/|I_B|$, describe how often a type participates in the pair. They are useful for exploration, but are not measures of final compression. An informative next experiment is to inspect **residual blocks** that the existing interval algorithm failed to encode economically, then test recurrent adjacent or fixed-offset configurations without imposing periodicity. Compare before/after costs and ensure that a complete baseline with residuals is preserved. No new algorithm should be prioritized solely because it detects more sequences.

### 11.7 Possible computation benefit (hypothesis)

A horizontal motif could allow a specialized SpMV kernel to retain output accumulators across several blocks, and a vertical motif could allow reuse of the same input vector segment. Both might reduce index and loop overhead. But an efficient ordinary blocked SpMV may already exploit these properties. No SpMV timing, hardware measurements, or realized storage savings have been established by the coverage experiments. The motif definition should distinguish the numerical matrices from their support IDs: repeated supports do not imply repeated coefficients.

## 12. Research limitations and reporting checklist

- **Exactness has two meanings:** `Grouping='exact'` is numerical block equality; `exact_intervals` means no missing theoretical positions. Either grouping can use either interval method.
- **No optimality claim:** exact intervals are exact in their coverage semantics; the multiple-rule selection is greedy. The holes endpoint search is mathematically exact for one fixed class and current residual set under its cost assumptions.
- **Cost is not bytes/bits:** dictionary, coefficients, block-size metadata, scan identifiers, full domain information, and realistic rule/exception code lengths must be accounted for before claiming a complete lossless compression ratio.
- **No finalized block-size ranking:** a larger block may reduce number of coordinates but increase support diversity, dictionary cost or internal sparsity. Comparing proxy costs across $b$ does not compare the same fully encoded information.
- **Direction independence:** row, column and diagonal results are independent alternatives, not an already optimized combined cover. Anti-diagonals and other displacement vectors remain unexplored in this implementation.
- **Selection and caps:** zero selected rules does not prove an absence of candidate periodicity. Report the minimum hits, period cap, grouping, rule cost and holes cost. The historical and additional BCS caps differ.
- **Symmetry:** legacy structural screens use upper block triangle comparisons; periodic mining uses the full grid. State denominator and domain explicitly when combining results.
- **Coverage and benefit:** high coverage may be achieved using expensive rules. Always report final proxy cost, residual count, rule count and hole count, not just percentages. Actual storage and computational advantages remain unmeasured.
- **Reproducibility:** pin the code revision and exact input files; record software versions, numeric precision, parameters, tie-breaking/selection order and test results. Preserve original coordinates. Report whether any candidate shortcuts were enabled.
- **Future work:** realistic cost model; combined-direction cover; residual correlation experiments; possible nonadjacent motifs; empirical runtime and storage comparison; understand physical origin of large recurring periods; clarify $R_a$ with supervisor.

Before writing the methods section of a paper, check that the final code version has the same behavior as this pinned snapshot, and that reported experiments were run on that version. This README documents inspected code and derives mathematical properties; it is not an independent replication of the entire experiment.

## 13. Source map and bibliography

### Primary implementation references (pinned branch commit)

- [Legacy block analysis](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/analyze_blocks.m), `analyze_bandwidth.m`, `compare_block_sizes.m`, `split_near_band.m` — Sections 2–4.
- [Block type grouping](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/private/periodic_support_groups.m), `mine_periodic_supports.m`, `periodic_sequence_input.m`, `periodic_options.m` — Sections 4–6.
- [Exact interval solver](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/private/solve_periodic_exact.m), `periodic_pair_periods.m`, `periodic_selection.m` — Sections 6–7.
- [Holes interval solver](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/private/solve_periodic_holes.m) — Section 8, notably `holePrefix` and `bestInterval`.
- [Test suite](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/test_periodic_supports.m) — Section 9.7.
- [Experimental exporter](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/scripts/export_periodic_coverage.m), `generate_periodic_coverage_plan.py`, `assemble_periodic_coverage.py` — Section 9.
- [Periodic support documentation](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/docs/periodic_supports.md), [BCS block grouping documentation](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/docs/bcs_block_groupings.md), [coverage reproduction instructions](https://github.com/AgentButterfly/matrix-patterns/blob/f7b4a93946e27ecc04691759665176efd2332d09/docs/periodic_coverage.md), `RESEARCH_HANDOFF_CODEX.md`.

### Literature discussed in the research conversation

These are background references, not claims that their full algorithms were implemented. Check original papers before final bibliographic citation and before attributing algorithmic details.

- Galbrun et al. (2018), *Mining Periodic Patterns with a MDL Criterion*, [arXiv:1807.01706](https://arxiv.org/abs/1807.01706). Main inspiration for periodic event representations and rule selection by coding cost.
- Nevill-Manning and Witten (1997), *Identifying Hierarchical Structure in Sequences: A Linear-Time Algorithm*, JAIR 7, 67–82. [arXiv:cs/9709102](https://arxiv.org/abs/cs/9709102). SEQUITUR, repeated ordered substrings and hierarchical grammar rules.
- Larsson and Moffat (2000), *Off-line Dictionary-Based Compression*, [DOI:10.1109/5.892708](https://doi.org/10.1109/5.892708). Re-Pair; an alternative sequence grammar-compression direction.
- Tatti and Vreeken (2012), *The Long and the Short of It: Summarising Event Sequences with Serial Episodes*, [project page](https://vreeken.eu/prj/sqs/). Selection of serial episodes by description length.
- Galbrun, *The Minimum Description Length Principle for Pattern Mining: A Survey*, [DOI:10.1007/s10618-022-00846-z](https://doi.org/10.1007/s10618-022-00846-z). General background on MDL pattern mining.

### Documentation provenance

The implemented methods and experiment protocol are grounded in the pinned repository files inspected during this documentation task. Mathematical proofs, complexity bounds and worked examples are explanatory derivations; Section 11 preserves proposals from the research conversation. No new matrix experiments or test executions were performed for this README. It is intentionally a separate `README_ALGORITHMS.md` rather than replacing the existing repository README without instruction.
