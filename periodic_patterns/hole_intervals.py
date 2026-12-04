"""Step 4B: sparse constrained maximum-subarray search, with inspectable arrays."""
from dataclasses import dataclass
from .periods import ResidueClass
from .interval import Interval

@dataclass(frozen=True)
class HoleClass:
    residue_class: ResidueClass
    H: tuple[int, ...]  # cumulative holes from first actual occurrence

    @property
    def positions(self):
        return self.residue_class.positions

@dataclass(frozen=True)
class EndpointSearch:
    """Indices i,j and best_start are 0-based Python indices into actual positions.

    Q contains the initial zero; A and B have one entry per actual occurrence.
    prefix_min and best_start have one entry per eligible right endpoint,
    starting at j = r_min-1. All arrays are exposed for inspection.
    """
    interval: Interval
    gain: float
    i: int
    j: int
    Q: tuple[float, ...]
    A: tuple[float, ...]
    B: tuple[float, ...]
    prefix_min: tuple[float, ...]
    best_start: tuple[int, ...]
    endpoint_gains: tuple[float, ...]


def construct_hole_prefix(cls: ResidueClass) -> HoleClass:
    x = cls.positions
    H = tuple((t-x[0])//cls.p-j for j,t in enumerate(x)) if x else ()
    return HoleClass(cls,H)


def best_hole_interval(hole_class: HoleClass, R, config):
    """Return the best admissible interval even if its gain is nonpositive.

    None means fewer than r_min actual occurrences. O(n) per class (assuming
    O(1) residual membership); no theoretical slots or holes are expanded.
    """
    cls = hole_class.residue_class
    x, H = cls.positions, hole_class.H
    n, m = len(x), config.r_min
    if n < m:
        return None
    # Q[j] contains the benefit of the first j actual occurrences.
    Q = [0.0]
    for t in x:
        Q.append(Q[-1]+(config.c_point if t in R else 0))
    A = [Q[i]-config.c_hole*H[i] for i in range(n)]
    B = [Q[j+1]-config.c_hole*H[j] for j in range(n)]
    minimum, min_i = float('inf'), -1
    best_gain, best_i, best_j = -float('inf'), -1, -1
    prefix_min, best_start, endpoint_gains = [], [], []
    for j in range(m-1,n):
        new_i = j-m+1
        if A[new_i] < minimum:  # ties: earliest start
            minimum, min_i = A[new_i], new_i
        gain = B[j]-minimum-config.c_rule
        prefix_min.append(minimum)
        best_start.append(min_i)
        endpoint_gains.append(gain)
        if gain > best_gain:  # ties: earliest end
            best_gain, best_i, best_j = gain,min_i,j
    interval = Interval(cls.distribution,cls.p,cls.a,x[best_i:best_j+1])
    return EndpointSearch(interval,best_gain,best_i,best_j,tuple(Q),tuple(A),tuple(B),
                          tuple(prefix_min),tuple(best_start),tuple(endpoint_gains))
