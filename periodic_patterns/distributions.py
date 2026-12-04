"""Step 2: D_{alpha,line}^{direction} on all occupied parallel lines."""
from collections import defaultdict
from dataclasses import dataclass
from numbers import Integral
from .matrix_analysis import MatrixAnalysis

DIRECTIONS = ('row', 'column', 'diagonal')

@dataclass(frozen=True)
class Distribution:
    alpha: int
    direction: str
    line: int
    positions: tuple[int, ...]
    bounds: tuple[int, int]

    def __post_init__(self):
        if self.direction not in DIRECTIONS:
            raise ValueError('unknown direction')
        if any(isinstance(t, bool) or not isinstance(t, Integral) for t in self.positions):
            raise ValueError('positions must be integers')
        if tuple(sorted(set(self.positions))) != self.positions:
            raise ValueError('positions must be sorted and distinct')
        lo, hi = self.bounds
        if lo < 1 or hi < lo or any(not lo <= t <= hi for t in self.positions):
            raise ValueError('invalid scan bounds or occurrence position')

    @property
    def D(self):
        return frozenset(self.positions)

    def block_position(self, t: int) -> tuple[int, int]:
        if not self.bounds[0] <= t <= self.bounds[1]:
            raise ValueError('position outside the scan line')
        if self.direction == 'row':
            return self.line, t
        if self.direction == 'column':
            return t, self.line
        return t, t+self.line


def construct_D(analysis: MatrixAnalysis, directions=DIRECTIONS):
    """Return a dict keyed by (alpha, direction, line); omit empty distributions."""
    if isinstance(directions, str):
        directions = (directions,)
    directions = tuple(dict.fromkeys(directions))
    if any(d not in DIRECTIONS for d in directions):
        raise ValueError('unknown direction')
    M, N = analysis.grid_shape
    distributions = {}
    for alpha, event in sorted(analysis.events.items()):
        for direction in directions:
            groups = defaultdict(list)
            for i,j in event.G:
                line, t = {'row': (i,j), 'column': (j,i), 'diagonal': (j-i,i)}[direction]
                groups[line].append(t)
            for line, times in sorted(groups.items()):
                if direction == 'row':
                    bounds = (1,N)
                elif direction == 'column':
                    bounds = (1,M)
                else:
                    bounds = (max(1,1-line), min(M,N-line))
                key = (alpha,direction,line)
                distributions[key] = Distribution(*key, tuple(sorted(times)), bounds)
    return distributions
