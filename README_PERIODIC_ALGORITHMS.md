# Periodicity detection in sparse block matrices

## Mathematical formalism and two greedy algorithms

This document describes exclusively the two implemented periodicity detection methods: exact periodic intervals and periodic intervals with holes. Notation follows the research notebook. Implementation reference: [matrix-patterns, periodic-coverage snapshot](https://github.com/AgentButterfly/matrix-patterns/tree/f7b4a93946e27ecc04691759665176efd2332d09/scripts).

## 1. Common mathematical formalism

### 1.1 Block decomposition and events

Let $A\in\mathbb R^{m\times n}$ be a sparse matrix, and let $b\in\mathbb N^*$ be a fixed block size. Partition $A$ into contiguous blocks $B_{ij}$ of nominal dimensions $b\times b$. The block grid is

$$
\mathcal B=\{1,\ldots,M\}\times\{1,\ldots,N\},\qquad
M=\lceil m/b\rceil,\quad N=\lceil n/b\rceil.
$$

The actual dimensions of $B_{ij}$ are $h_i=\min(b,m-(i-1)b)$ and $w_j=\min(b,n-(j-1)b)$. Partial boundary blocks are not padded. Define the occupied grid

$$\mathcal B^+=\{(i,j)\in\mathcal B:B_{ij}\ne 0\}.$$

For a block $B$, its local support is

$$\operatorname{supp}(B)=\{(u,v): B_{uv}\ne0\}.$$

An **event** $\alpha$ is a distinct block pattern under a chosen equivalence relation, not an individual occurrence of that pattern. Let $\mathcal E$ be the set of events present among occupied blocks. Two equivalence relations were used in the experiments:

- **Same support (`Grouping='support'`):** $B\sim B'$ iff their shapes and local supports are identical. Numerical values are ignored.
- **Block equality (`Grouping='exact'`):** $B\sim B'$ iff their shapes and corresponding numerical coefficients are identical, without a numerical tolerance.

Mathematically, an event is an equivalence class; computationally it is assigned an identifier. An occurrence of an event is one block coordinate belonging to that class. A singleton class is also an event, even though no periodic repetition can be detected for it.

For support grouping, the code constructs a canonical signature from the actual shape and sorted row-major indices of the nonzeros. Exact grouping additionally includes coefficient bytes. A sparse logical bitmap represents the support of each group. This avoids comparing all pairs of dense blocks. Empty blocks are excluded from the event sets but their positions remain part of the coordinate domain.

### 1.2 Global occurrence sets

For each $\alpha\in\mathcal E$, define

$$\boxed{G_\alpha=\{(i,j)\in\mathcal B^+: B_{ij}\in\alpha\}.}$$

The $G_\alpha$ form a partition of the occupied grid:

$$\bigcup_{\alpha\in\mathcal E}G_\alpha=\mathcal B^+,\qquad G_\alpha\cap G_\beta=\varnothing\quad(\alpha\ne\beta).$$

### 1.3 Restriction to a search direction

Fix an event $\alpha$, a direction $\delta$, and one scan line $\ell$ within that direction. Define the one-dimensional occurrence distribution $D_{\alpha,\ell}^{\delta}$ as follows.

| Direction | Line identifier | Position $t$ | Occurrence distribution |
|---|---|---|---|
| Row | $i$ | $j$ | $D_{\alpha,i}^{\mathrm{row}}=\{t:(i,t)\in G_\alpha\}$ |
| Column | $j$ | $i$ | $D_{\alpha,j}^{\mathrm{col}}=\{t:(t,j)\in G_\alpha\}$ |
| Diagonal | $d=j-i$ | $i$ | $D_{\alpha,d}^{\mathrm{diag}}=\{t:(t,t+d)\in G_\alpha\}$ |

Row bounds are $[1,N]$, column bounds are $[1,M]$, and diagonal bounds are

$$[\max(1,1-d),\min(M,N-d)].$$

Every signed diagonal offset $1-M\le d\le N-1$ is eligible, not just $d=0$. Empty event distributions need not be explicitly processed. Anti-diagonals are not included. Indices are 1-based and refer to actual grid coordinates, not ranks among occupied blocks.

For the remainder of each algorithm, fix the event and scan line and abbreviate

$$D_\alpha=D_{\alpha,\ell}^{\delta}=\{t_1<t_2<\cdots<t_q\},\qquad q=|D_\alpha|.$$

The algorithms process these distributions independently. A block can be covered in more than one direction; the resulting coverage figures are not additive across directions.

### 1.4 Representation costs

The objective is to replace explicit occurrence positions by compact periodic rules whenever this decreases the representation cost.

- $c_{\mathrm{pt}}>0$: cost of representing one residual occurrence explicitly.
- $c(I)\ge0$: cost of representing an exact periodic interval $I$ through its parameters, such as starting position $\tau$, period $p$, and repetition count $r$ (or last position).
- $c_{\mathrm{rule}}\ge0$: constant rule cost used in our experiments, so $c(I)=c_{\mathrm{rule}}$.
- $c_{\mathrm{hole}}\ge0$: cost of explicitly recording one missing expected position in a periodic interval with holes.

For example, the positions $\{2,5,8,11,14,17,20,23\}$ can be stored explicitly at cost $8c_{\mathrm{pt}}$ or reconstructed from $(\tau,p,r)=(2,3,8)$ at rule cost $c_{\mathrm{rule}}$. If one integer cost one unit and only these three parameters were needed, a natural illustrative rule cost would be 3. **This is not the rule cost used in the reported experiments.** The implemented costs are configurable abstract weights, not a fully specified encoding in bits or bytes. Event identifiers, scan-line metadata, dictionaries and numerical values are not separately charged in this positional model.

#### Actual code parameters

| MATLAB option | Meaning | Default | Published coverage experiments |
|---|---|---:|---:|
| `PointCost` | $c_{\mathrm{pt}}$ | 1 | 1 |
| `RuleCost` | $c_{\mathrm{rule}}$ | 5 | 5 or 2 |
| `HoleCost` | $c_{\mathrm{hole}}$ | 1 | 1 (holes method only) |
| `MinRepetitions` | $r_{\min}$, minimum actual occurrences in a candidate | 3 | 3 |
| `MaxPeriod` | optional upper bound on $p$ | `Inf` | historical: `Inf`; additional BCS: 348 |
| `PeriodStrategy` | holes-method period enumeration | `exhaustive` | `exhaustive` |

Historical experiments primarily use rule cost 5, with an additional cost-2 setting; the later BCS settings use both 2 and 5. The cap 348 in the later BCS batch is the largest selected period in the earlier unbounded benchmark, not a mathematical upper bound valid for all matrices.

The exact solver also accepts a nonnegative function `RuleCost(candidate)`, and the holes solver accepts a nonnegative function `RuleCost(period)`. The latter is independent of the endpoints, which is essential to its prefix-minimum optimization. `HoleCost` can be zero; `PointCost` must be strictly positive. Both methods accept integer `MinRepetitions >= 2`.

At rule cost 5, a hole-free rule must cover at least six **new** occurrences to yield strictly positive gain. At cost 2, it must cover at least three. In the holes method, if a rule has $h$ holes, its gain is positive only if the number of newly covered occurrences exceeds $c_{\mathrm{rule}}+h$ under the published point and hole costs of 1.

## 2. Method 1 — Exact periodic intervals

### Step 1 — Construct the event sets

For the chosen block size, construct $G_\alpha$ for every event $\alpha\in\mathcal E$ as defined above.

### Step 2 — Restrict to the chosen scan line

Choose a direction and a line. Construct $D_\alpha=\{t_1<\cdots<t_q\}$ from $G_\alpha$. If $q<r_{\min}$, no interval is eligible and all occurrences remain residual.

### Step 3 — Determine candidate periods and intervals

#### 3.1 Candidate periods

An exact periodic interval with at least two occurrences necessarily contains a pair of observed positions separated by its period. Thus the candidate periods are

$$P_\alpha=\{|x-y|:x,y\in D_\alpha,\ x\ne y\}.$$

If $q\ge r_{\min}$, every admissible period must also satisfy

$$1\le p\le P_{\max}=\min\left(\texttt{MaxPeriod},\left\lfloor\frac{t_q-t_1}{r_{\min}-1}\right\rfloor\right).$$

Indeed, $r_{\min}$ occurrences separated by $p$ require a span of at least $(r_{\min}-1)p$. The code retains positive pair differences at most $P_{\max}$. It marks these differences using a bounded two-pointer traversal of sorted positions.

#### 3.2 Exact maximal intervals

For each $p\in P_\alpha$ satisfying the cap, define an exact periodic interval by

$$I(\tau,p,r)=\{\tau+kp: k=0,\ldots,r-1\}\subseteq D_\alpha,$$

with

$$r\ge r_{\min},\qquad \tau-p\notin D_\alpha,\qquad \tau+rp\notin D_\alpha.$$

The last two conditions ensure maximality: the progression cannot be extended by one step of size $p$ at either end. Its last position is $\tau+(r-1)p$. The repetition count is $r=|I|$.

To construct these intervals efficiently, partition $D_\alpha$ into congruence classes modulo $p$:

$$D_{\alpha,p,s}=\{t\in D_\alpha:t\equiv s\pmod p\},\qquad s=0,\ldots,p-1.$$

Sort each class in increasing order and split it whenever consecutive positions differ by more than $p$. Each resulting run is a maximal exact interval. Keep the runs containing at least $r_{\min}$ occurrences. Let $\mathcal I_\alpha$ be this candidate family over all periods and classes.

Example: for $D_\alpha=\{1,3,5,9,11,13,16,18,20\}$ and $p=2$, the residue-1 class splits into $\{1,3,5\}$ and $\{9,11,13\}$; the residue-0 class gives $\{16,18,20\}$. All three are eligible for $r_{\min}=3$.

For constant rule cost, a maximal exact interval dominates any of its subintervals: extending the interval adds no cost or holes and can only increase its coverage. Thus restricting to maximal intervals loses no better objective value in this constant-cost setting. If costs depend on endpoints or lengths, this dominance is not guaranteed; the implemented exact solver nevertheless uses maximal runs only.

### Step 4 — Select a representation of the distribution

#### 4.1 Residual occurrences and objective

Let $\mathcal J_k=\{I_1,\ldots,I_k\}$ be the selected intervals after $k$ iterations. Define

$$R_k=D_\alpha\setminus\bigcup_{j=1}^k I_j.$$

Initially $\mathcal J_0=\varnothing$ and $R_0=D_\alpha$. The cost of the representation is

$$\boxed{J(\mathcal J_k)=\sum_{j=1}^k c(I_j)+c_{\mathrm{pt}}|R_k|.}$$

The initial cost is $J(\varnothing)=q c_{\mathrm{pt}}$. The ideal optimization problem is $\min_{\mathcal J\subseteq\mathcal I_\alpha}J(\mathcal J)$. The code uses greedy selection rather than enumerating every subset.

#### 4.2 Marginal gain

For a candidate $I$, the number of newly covered occurrences is

$$a_k(I)=|I\cap R_k|.$$

After adding $I$, the residual becomes $R_k\setminus I$. Therefore

$$\begin{aligned}
\Delta_k(I)&=J(\mathcal J_k)-J(\mathcal J_k\cup\{I\})\\
&=c_{\mathrm{pt}}|I\cap R_k|-c(I).
\end{aligned}$$

Only candidates with strictly positive gain are useful. Previously covered positions can belong to a new interval, but they produce no additional saving. They are overlaps, not holes.

#### 4.3 Greedy choice and stopping criterion

Choose

$$I^*\in\arg\max_{I\in\mathcal I_\alpha\setminus\mathcal J_k}\Delta_k(I).$$

If no candidates remain, or $\max_I\Delta_k(I)\le0$, stop. Otherwise update

$$\mathcal J_{k+1}=\mathcal J_k\cup\{I^*\},\qquad R_{k+1}=R_k\setminus I^*.$$

Repeat the gain calculation using the new residual. The stopping condition concerns the **gain**, not the interval itself. Ties in the implementation use the first maximum in the generated candidate ordering.

#### 4.4 Implementation of marginal coverage

The exact solver generates candidates once. Candidates with $c_{\mathrm{pt}}|I|\le c(I)$ can be excluded from selection because their gain cannot increase as the residual shrinks. They remain in the detailed candidate output of the standalone solver.

For the remaining candidates, construct a sparse incidence matrix $W$ with $W_{ij}=1$ iff occurrence $t_i$ belongs to candidate $I_j$. Let $u_k\in\{0,1\}^q$ indicate the residual positions. Then all candidate gains are computed simultaneously:

$$\boldsymbol\Delta_k=c_{\mathrm{pt}}W^\top u_k-\boldsymbol c.$$

This avoids repeated explicit set intersections. When an interval is selected, set its covered entries in $u_k$ to zero. The sparse matrix stores only candidate memberships, not a dense copy of the original matrix.

### Pseudocode — Method 1

```text
Input: D_alpha, point cost, rule cost, minimum repetitions, period cap
Output: selected exact intervals, residual occurrences

P <- bounded positive pair differences of D_alpha
Candidates <- empty
for p in P:
    group D_alpha by residue modulo p
    split each sorted class wherever consecutive positions differ from p
    retain each maximal run of at least minimum repetitions
    add retained runs to Candidates

Selected <- empty
R <- D_alpha
while Candidates is not empty:
    compute gain(I) = point_cost * |I intersect R| - cost(I)
    choose I* with greatest gain
    if gain(I*) <= 0: break
    add I* to Selected
    R <- R minus I*
    remove I* from consideration
return Selected, R
```

### Worked example

Let $D_\alpha=\{1,2,3,4,5,8,11,14\}$, with $c_{\mathrm{pt}}=1$, $c_{\mathrm{rule}}=2$, $r_{\min}=3$ and period cap 3.

The period-1 interval $I_1=\{1,2,3,4,5\}$ has gain $5-2=3$. The period-3 interval $I_2=\{2,5,8,11,14\}$ also has gain 3 initially. The implementation selects the period-1 interval first. Then $R_1=\{8,11,14\}$, and the gain of $I_2$ becomes $3-2=1$. Both are selected. Positions 2 and 5 overlap but are counted once in coverage.

The initial cost is 8; the final cost is $2+2=4$, with no residual occurrences.

## 3. Method 2 — Periodic intervals with holes

The second method relaxes the requirement that every expected position of a periodic interval must contain event $\alpha$. Missing occurrences are represented explicitly as exceptions (holes). There is no displacement or shift correction: each observed occurrence must still lie on the exact arithmetic grid defined by the rule.

### Step 1 — Construct the event sets

Construct the same global event sets $G_\alpha$ as in Method 1.

### Step 2 — Restrict to the chosen scan line

Choose the direction and line, and construct $D_\alpha=\{t_1<\cdots<t_q\}$. This is the original distribution; it remains fixed throughout the algorithm. The residual distribution changes during greedy selection, but holes are always defined relative to the original distribution.

### Step 3 — Determine admissible periods and periodic intervals

#### 3.1 Candidate periods

Unlike the exact method, the implemented holes method explores **all positive integer periods up to the admissible bound by default**:

$$P_\alpha^{\mathrm{holes}}=\{1,2,\ldots,P_{\max}\},\qquad
P_{\max}=\min\left(\texttt{MaxPeriod},\left\lfloor\frac{t_q-t_1}{r_{\min}-1}\right\rfloor\right).$$

If $q<r_{\min}$, there are no eligible intervals. The bound is valid because even with holes, at least $r_{\min}$ actual occurrences in one congruence class require a span of at least $(r_{\min}-1)p$.

An optional `PeriodStrategy='pair_differences'` restricts the search to observed positive pair differences. However, that strategy is incomplete for intervals with holes: an admissible period need not itself appear as a difference between two actual occurrences.

For example, consider $D_\alpha=\{1,5,11\}$ and $p=2$. The progression $\{1,3,5,7,9,11\}$ contains all three observed positions, yet the observed positive pair differences are $\{4,6,10\}$. The exhaustive period search can find period 2; the pair-difference strategy cannot. This is also a test case in `test_periodic_supports.m`.

#### 3.2 Periodic span, actual occurrences and holes

Fix a period $p$ and a residue $s$. Define

$$D_{\alpha,p,s}=\{t\in D_\alpha:t\equiv s\pmod p\}.$$

Take two observed positions $x,y$ from the same congruence class, with $x\le y$. The candidate interval is the arithmetic span

$$I(x,p,y)=\{x+kp:0\le k\le (y-x)/p\}.$$

Equivalently, writing $\tau=x$ and $r=(y-x)/p+1$,

$$I(\tau,p,r)=\{\tau+kp:0\le k<r\}.$$

Here $r$ counts the theoretical slots, including holes. Define the actual covered occurrences and the holes separately:

$$\boxed{O(I)=I\cap D_\alpha,\qquad H(I)=I\setminus D_\alpha.}$$

Thus $I=O(I)\mathbin{\dot\cup}H(I)$ and

$$r=|O(I)|+|H(I)|.$$

The eligibility constraint is $|O(I)|\ge r_{\min}$, not merely $r\ge r_{\min}$. In the code, `repetitions` counts observed occurrences; the theoretical slot count is exported separately as `span_slots`.

A hole is a position at which event $\alpha$ does not occur. It may be an empty block or a block belonging to a different event. A position already covered by another selected rule for $\alpha$ is **not** a hole.

#### 3.3 Why intervals are not restricted to maximal spans

For a fixed period and residue, consider the complete span from the first observed position to the last. Unlike Method 1, extending a span may add holes and increase the cost. Consequently, a shorter interval may be more advantageous than the complete span.

For example, take $D_\alpha=\{1,2,3,4,5,6,20,21,22,23,24,25\}$, $p=1$, and the default costs $(c_{\mathrm{pt}},c_{\mathrm{rule}},c_{\mathrm{hole}})=(1,5,1)$. The entire span from 1 to 25 has 12 observed occurrences and 13 holes. Its initial gain is $12-5-13=-6$. The two hole-free spans from 1 to 6 and from 20 to 25 each have gain $6-5=1$.

Therefore, we consider every eligible pair of observed endpoints within each congruence class, rather than only maximal spans. Restricting endpoints to observed positions is sufficient for nonnegative hole costs and endpoint-independent rule costs: removing leading or trailing holes cannot decrease the gain.

Let $\mathcal I_\alpha^{\mathrm{holes}}$ denote the resulting implicit family of candidates. The implementation does not explicitly materialize all endpoint pairs.

### Step 4 — Select a representation of the distribution

#### 4.1 Residual occurrences and objective

Let $\mathcal J_k=\{I_1,\ldots,I_k\}$ be the selected intervals. Define

$$R_k=D_\alpha\setminus\bigcup_{j=1}^k O(I_j).$$

Initially, $R_0=D_\alpha$ and $\mathcal J_0=\varnothing$.

For the implemented linear hole cost, the total cost is

$$\boxed{J(\mathcal J_k)=\sum_{j=1}^k\left[c_{\mathrm{rule}}(p_j)+c_{\mathrm{hole}}|H(I_j)|\right]+c_{\mathrm{pt}}|R_k|.}$$

In the experiments, $c_{\mathrm{rule}}(p_j)=c_{\mathrm{rule}}$ is constant. Each selected rule pays its own exception cost, even if another rule has a hole at the same coordinate.

#### 4.2 Marginal gain

For a candidate $I$, define

$$a_k(I)=|O(I)\cap R_k|.$$

Adding $I$ removes exactly those newly covered occurrences from the residual distribution. The resulting reduction in cost is

$$\begin{aligned}
\Delta_k(I)&=J(\mathcal J_k)-J(\mathcal J_k\cup\{I\})\\
&=c_{\mathrm{pt}}a_k(I)-c_{\mathrm{rule}}(p)-c_{\mathrm{hole}}|H(I)|.
\end{aligned}$$

A candidate is advantageous if and only if $\Delta_k(I)>0$.

#### 4.3 Greedy choice

Choose

$$I^*\in\arg\max_{I\in\mathcal I_\alpha^{\mathrm{holes}}\setminus\mathcal J_k}\Delta_k(I).$$

If there is no candidate with positive gain, stop. Otherwise update

$$\mathcal J_{k+1}=\mathcal J_k\cup\{I^*\},\qquad R_{k+1}=R_k\setminus O(I^*).$$

The holes are not removed from $R_k$ because they were never members of $D_\alpha$. Recompute the best interval using the new residual distribution.

### Step 5 — Efficient search for the best interval (prefix sums)

The preceding definition describes the candidate family mathematically, but enumerating every possible pair of endpoints would be quadratic within each congruence class at each greedy iteration. The actual solver obtains the exact best marginal gain within a class in linear time.

#### 5.1 Fix a period and a congruence class

Write the sorted observed positions of this class as

$$x_1<x_2<\cdots<x_n,\qquad x_i\equiv s\pmod p.$$

Every candidate interval is determined by endpoint indices $i,j$ satisfying

$$1\le i\le j\le n,\qquad j-i+1\ge r_{\min}.$$

Its observed occurrence set is $\{x_i,\ldots,x_j\}$. Its theoretical slot count is $(x_j-x_i)/p+1$, so the number of holes is

$$h(i,j)=\frac{x_j-x_i}{p}-(j-i).$$

Define the cumulative hole count

$$H_j=\frac{x_j-x_1}{p}-(j-1),\qquad H_1=0.$$

Then

$$\boxed{h(i,j)=H_j-H_i.}$$

The array $H$ is computed once for the class and does not change during greedy selection.

#### 5.2 Count newly covered occurrences using prefix sums

At iteration $k$, define

$$u_l^{(k)}=\begin{cases}1&x_l\in R_k,\\0&x_l\notin R_k.\end{cases}$$

Define the cumulative value of residual occurrences:

$$S_0=0,\qquad S_j=c_{\mathrm{pt}}\sum_{l=1}^j u_l^{(k)}.$$

Therefore, the saving from newly covered occurrences in the interval $[x_i,x_j]$ is $S_j-S_{i-1}$.

#### 5.3 Rewrite the gain

Using the two prefix arrays,

$$\begin{aligned}
g_k(i,j)&=S_j-S_{i-1}-c_{\mathrm{hole}}(H_j-H_i)-c_{\mathrm{rule}}(p)\\
&=\underbrace{S_j-c_{\mathrm{hole}}H_j}_{V_j}-\underbrace{(S_{i-1}-c_{\mathrm{hole}}H_i)}_{U_i}-c_{\mathrm{rule}}(p).
\end{aligned}$$

For a fixed right endpoint $j$, the best left endpoint minimizes $U_i$ among the eligible indices:

$$i^*(j)\in\arg\min_{1\le i\le j-r_{\min}+1} U_i.$$

Define the running prefix minimum

$$m_j=\min_{1\le i\le j-r_{\min}+1} U_i.$$

The maximum gain for this right endpoint is

$$\boxed{g_k^*(j)=V_j-m_j-c_{\mathrm{rule}}(p).}$$

The best interval in the class follows by maximizing $g_k^*(j)$ for $j=r_{\min},\ldots,n$ and retaining the minimizing left endpoint.

#### 5.4 Linear-time implementation

The admissible left endpoint set grows by exactly one index when the right endpoint advances. A running minimum (`cummin` in MATLAB/Octave) is sufficient to maintain the best left endpoint. Thus the solver calculates prefix sums, prefix minima, and the maximum gain in $O(n)$ time for a class of $n$ occurrences, rather than testing $O(n^2)$ endpoint pairs.

The implementation compares the best result across all eligible classes and periods to find the global best **single next interval**. After selecting that interval, the residual flags change, so the residual prefix sums and best endpoints are recomputed. The original occurrence lists and hole prefix arrays remain fixed.

If the number of currently uncovered occurrences in a class times the point cost, minus the rule cost, is no greater than the best gain found so far, the class can be skipped: nonnegative hole costs can only reduce that upper bound.

With constant rule cost, the implementation also strengthens the minimum occurrence bound to

$$r_{\mathrm{search}}=\max\left(r_{\min},\left\lceil c_{\mathrm{rule}}/c_{\mathrm{pt}}\right\rceil\right).$$

It uses this bound for class filtering, the period cap, and endpoint eligibility. Equality with the rule cost may remain in the search but cannot be selected without a strictly positive gain. For the reported default costs this bound is 5, while positive gain requires at least 6 new occurrences in a hole-free interval.

### Pseudocode — Method 2

```text
Input: D_alpha, point cost, rule cost, hole cost,
       minimum repetitions, period cap
Output: selected periodic intervals with holes, residual occurrences

Determine admissible period bound and minimum occurrence bound
Classes <- empty
for each admissible positive integer period p:
    group D_alpha by residue modulo p
    for each sufficiently large class:
        store sorted positions x and cumulative hole counts H
        add class to Classes

Selected <- empty
R <- D_alpha
repeat:
    best_gain <- 0
    best_interval <- none
    for each stored class (p, x, H):
        u <- residual membership flags for x
        if point_cost * sum(u) - rule_cost(p) <= best_gain:
            continue
        S <- prefix sum of point_cost * u, with initial zero
        U_i <- S_(i-1) - hole_cost * H_i
        V_j <- S_j - hole_cost * H_j
        maintain prefix minima of U_i and their minimizing indices
        for each eligible right endpoint j:
            i <- minimizing eligible left endpoint
            gain <- V_j - U_i - rule_cost(p)
            if gain > best_gain:
                save this interval and its gain
    if best_gain <= 0: break
    I* <- best_interval
    compute actual occurrences O(I*) and holes H(I*)
    add I* and its holes to Selected
    R <- R minus O(I*)
return Selected, R
```

### Worked example: why holes can be advantageous

Use the test distribution $D_\alpha=\{1,2,\ldots,103\}\setminus\{21,42,63\}$. There are 100 observed occurrences, and the period cap is fixed at 1 to isolate the effect of holes. Use $c_{\mathrm{pt}}=1$, $c_{\mathrm{rule}}=5$, $c_{\mathrm{hole}}=1$.

The exact method selects four maximal intervals: $[1,20]$, $[22,41]$, $[43,62]$, $[64,103]$ (each with step 1). It covers all occurrences at cost $4\times5=20$.

The holes method selects a single interval from 1 to 103, with period 1 and three holes. Its cost is $5+3=8$, and its gain relative to the explicit baseline is $100-8=92$.

This example is included in the repository's tests. The result is a comparison under the prescribed cost model, not an actual byte-level compression measurement.

## 4. Output and guarantees of the two algorithms

For each event and line, both methods return selected rules and the residual occurrence set. The stored rule parameters include `period`, `residue`, `first`, `last`, `repetitions` (actual observed count), `occurrences`, `holes`, `newOccurrences`, `overlap`, `ruleCost`, `exceptionCost`, and `gain`.

- Exact reconstruction: $I=\{\texttt{first}+kp:0\le k\le(\texttt{last}-\texttt{first})/p\}$.
- Reconstruction with holes: subtract the explicitly recorded hole positions from that progression.

For $k$ selected rules, let $N_{\mathrm{cov}}=q-|R_k|$. At constant costs, the final representation cost is

$$C_{\mathrm{exact}}=k c_{\mathrm{rule}}+c_{\mathrm{pt}}|R_k|,$$

$$C_{\mathrm{holes}}=k c_{\mathrm{rule}}+c_{\mathrm{hole}}\sum_{j=1}^k|H(I_j)|+c_{\mathrm{pt}}|R_k|.$$

For $q>0$, coverage is $N_{\mathrm{cov}}/q$, whereas relative modeled cost reduction is $1-C/(q c_{\mathrm{pt}})$. They are different metrics. The aggregate directional coverage uses all occupied blocks in the matrix as its denominator, with distinct covered coordinates counted once within a direction.

Both algorithms decrease the modeled cost strictly at every iteration. Each selected rule covers at least one previously uncovered occurrence, so termination occurs in at most $q$ selections. The total reduction in cost equals the sum of the selected marginal gains. A zero-coverage result does not necessarily mean that the distribution contains no periodic structures; it means no rule was selected under the prescribed constraints and costs.

The exact method exhaustively generates eligible maximal exact runs within the period cap. The default holes method searches all admissible periods and finds the best eligible endpoints at each iteration. However, **both selection algorithms are greedy, not globally optimal**: they maximize the immediate reduction in cost rather than solving the entire combinatorial selection problem. The holes candidate family includes all exact intervals at equivalent bounds and costs, but the greedy holes solution is not necessarily cheaper than the greedy exact solution.

The constant rule cost, linear per-hole cost and independent per-line encoding are modeling choices. The algorithms do not establish a fully specified lossless matrix encoding, actual storage savings, or improved sparse matrix-vector multiplication performance.

## 5. Implementation reference

Source paths relative to the pinned repository snapshot:

| File | Role |
|---|---|
| `scripts/private/periodic_support_groups.m` | Event construction and global coordinate groups |
| `scripts/private/mine_periodic_supports.m` | Row, column and signed-diagonal distributions |
| `scripts/private/periodic_options.m` | Default costs and algorithm options |
| `scripts/private/periodic_pair_periods.m` | Bounded pair differences |
| `scripts/private/solve_periodic_exact.m` | Maximal exact runs and sparse-incidence greedy selection |
| `scripts/private/solve_periodic_holes.m` | Congruence classes, hole prefix arrays and greedy endpoint search |
| `scripts/private/periodic_selection.m` | Final cost and residual summary |
| `scripts/greedy_periodic_exact.m` | Standalone exact-distribution solver |
| `scripts/greedy_periodic_with_holes.m` | Standalone holes-distribution solver |
| `scripts/mine_periodic_supports_exact.m` | Matrix-level exact solver |
| `scripts/mine_periodic_supports_holes.m` | Matrix-level holes solver |
| `scripts/test_periodic_supports.m` | Tests, including brute-force checks of maximal runs and best greedy gains |

Example invocation from the repository root in MATLAB or GNU Octave:

```matlab
addpath('scripts');
T = setdiff(1:103, [21 42 63]);
opts = {'PointCost',1,'RuleCost',5,'MinRepetitions',3,'MaxPeriod',1};
e = greedy_periodic_exact(T,[1 103],opts{:});
h = greedy_periodic_with_holes(T,[1 103],opts{:},'HoleCost',1);
% Repeat with RuleCost = 2 to examine the cheaper-rule setting.
```

This document follows the two algorithms in the research notebook and the inspected source implementation. The formulas and pseudocode explain the implementation rather than constituting a new algorithm. The tests referenced here were inspected, not independently rerun for this document.
