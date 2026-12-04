"""Common interval and greedy output objects for both methods."""
from dataclasses import dataclass
from .distributions import Distribution
from .config import Config

@dataclass(frozen=True)
class Interval:
    distribution: Distribution
    p: int
    a: int
    occurrences: tuple[int, ...]  # actual hits, including already covered hits

    def __post_init__(self):
        if self.p < 1 or not 1 <= self.a <= self.p or not self.occurrences:
            raise ValueError('invalid period, residue or empty interval')
        if tuple(sorted(set(self.occurrences))) != self.occurrences:
            raise ValueError('occurrences must be sorted and distinct')
        if any((t-1)%self.p+1 != self.a for t in self.occurrences):
            raise ValueError('occurrence outside residue class')

    @property
    def tau(self):
        return self.occurrences[0]

    @property
    def last(self):
        return self.occurrences[-1]

    @property
    def r(self):
        """Theoretical slots (exact: also the actual count)."""
        return (self.last-self.tau)//self.p+1

    @property
    def actual_count(self):
        return len(self.occurrences)

    @property
    def hole_count(self):
        return self.r-self.actual_count

    @property
    def theoretical_positions(self):
        return range(self.tau,self.last+1,self.p)

    @property
    def holes(self):
        """Materialize holes only on request, not during endpoint optimization."""
        hits = set(self.occurrences)
        return tuple(t for t in self.theoretical_positions if t not in hits)

    @property
    def matched_blocks(self):
        return tuple(self.distribution.block_position(t) for t in self.occurrences)

    @property
    def hole_blocks(self):
        return tuple(self.distribution.block_position(t) for t in self.holes)

    def gain(self, R, config: Config):
        return config.c_point*sum(t in R for t in self.occurrences)-config.c_rule-config.c_hole*self.hole_count

@dataclass(frozen=True)
class Selection:
    interval: Interval
    newly_covered: tuple[int, ...]
    overlap: tuple[int, ...]
    gain: float


def select_interval(interval, R, config):
    """Record marginal gain before changing the residual set (caller updates R)."""
    return Selection(interval, tuple(t for t in interval.occurrences if t in R),
                     tuple(t for t in interval.occurrences if t not in R),
                     interval.gain(R, config))

@dataclass(frozen=True)
class GreedyResult:
    distribution: Distribution
    config: Config
    method: str
    selected: tuple[Selection, ...]
    residual: frozenset[int]

    @property
    def selected_intervals(self):
        return tuple(s.interval for s in self.selected)

    @property
    def covered(self):
        return self.distribution.D-self.residual

    @property
    def coverage(self):
        n = len(self.distribution.positions)
        return len(self.covered)/n if n else 0.0

    @property
    def hole_count(self):
        return sum(i.hole_count for i in self.selected_intervals)

    @property
    def baseline_cost(self):
        return self.config.c_point*len(self.distribution.positions)

    @property
    def representation_cost(self):
        c = self.config
        return c.c_rule*len(self.selected)+c.c_hole*self.hole_count+c.c_point*len(self.residual)
