"""Readable object-oriented sparse matrix periodicity experiments."""
from .config import Config
from .block import Block
from .event import Event
from .matrix_analysis import MatrixAnalysis, construct_G
from .distributions import Distribution, construct_D
from .periods import ResidueClass, candidate_periods, construct_residue_classes, period_bound
from .interval import Interval, Selection, GreedyResult
from .exact_intervals import construct_exact_intervals
from .hole_intervals import HoleClass, EndpointSearch, construct_hole_prefix, best_hole_interval
from .greedy_exact import greedy_exact
from .greedy_holes import greedy_holes
