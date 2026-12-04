"""Step 3: cost-independent candidate periods."""
from dataclasses import dataclass
from collections import defaultdict
from .config import Config
from .distributions import Distribution


def period_bound(distribution: Distribution, config: Config) -> int:
    """A period with r_min actual hits needs at least (r_min-1)*p span."""
    D = distribution.positions
    if len(D) < config.r_min:
        return 0
    bound = (D[-1]-D[0])//(config.r_min-1)
    return min(bound, config.p_max) if config.p_max is not None else bound


def candidate_periods(distribution: Distribution, config: Config, method: str) -> tuple[int, ...]:
    """Exact: positive pair differences. Holes: all integers up to the bound.

    Both methods discard periods that cannot possibly contain r_min actual hits.
    """
    cap = period_bound(distribution, config)
    if method == 'holes':
        return tuple(range(1, cap+1))
    if method != 'exact':
        raise ValueError("method must be 'exact' or 'holes'")
    if cap == 0:
        return ()
    D = distribution.positions
    periods = set()
    for i, x in enumerate(D):
        for j in range(i+1, len(D)):
            p = D[j]-x
            if p > cap:
                break  # D is sorted
            periods.add(p)
    return tuple(sorted(periods))

@dataclass(frozen=True)
class ResidueClass:
    distribution: Distribution
    p: int
    a: int  # representative 1..p; p represents residue zero
    positions: tuple[int, ...]


def construct_residue_classes(distribution: Distribution, periods):
    """Return {(p,a): ResidueClass}, including only nonempty classes."""
    classes = {}
    for p in sorted(set(periods)):
        if p <= 0:
            raise ValueError('period must be positive')
        groups = defaultdict(list)
        for t in distribution.positions:
            a = (t-1) % p + 1
            groups[a].append(t)
        for a, times in sorted(groups.items()):
            classes[p,a] = ResidueClass(distribution,p,a,tuple(times))
    return classes
