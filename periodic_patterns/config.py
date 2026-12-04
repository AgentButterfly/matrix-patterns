"""All experiment parameters, passed explicitly rather than as globals."""
from dataclasses import dataclass
from math import isfinite
from numbers import Integral, Real

@dataclass(frozen=True)
class Config:
    b: int = 2
    r_min: int = 3
    c_point: float = 1.0
    c_rule: float = 5.0
    c_hole: float = 1.0
    p_max: int | None = None  # optional extra cap, in block steps

    def __post_init__(self):
        for name, lower in [('b', 1), ('r_min', 2)]:
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, Integral) or value < lower:
                raise ValueError(f'{name} must be an integer >= {lower}')
        if self.p_max is not None and (isinstance(self.p_max, bool) or not isinstance(self.p_max, Integral) or self.p_max < 1):
            raise ValueError('p_max must be a positive integer or None')
        for name in ('c_point', 'c_rule', 'c_hole'):
            value = getattr(self, name)
            if not isinstance(value, Real) or not isfinite(value) or value < 0:
                raise ValueError(f'{name} must be finite and nonnegative')
        if self.c_point == 0:
            raise ValueError('c_point must be positive')
