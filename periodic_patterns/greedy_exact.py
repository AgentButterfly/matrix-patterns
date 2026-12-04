"""Step 5A: explicit greedy selection over a static candidate list."""
from .interval import GreedyResult, select_interval


def greedy_exact(distribution, candidates, config):
    R = set(distribution.positions)
    selected = []
    # Deterministic ties: smaller p, then a, then starting position, then end.
    candidates = sorted(candidates, key=lambda I: (I.p,I.a,I.tau,I.last))
    for I in candidates:
        if I.distribution != distribution or I.hole_count or I.actual_count < config.r_min or not set(I.occurrences) <= distribution.D:
            raise ValueError('invalid exact candidate for this distribution/config')
    while R:
        best, best_gain = None, 0.0
        for I in candidates:
            gain = I.gain(R,config)
            if gain > best_gain:
                best, best_gain = I,gain
        if best is None:
            break
        selected.append(select_interval(best,R,config))
        R.difference_update(best.occurrences)
    return GreedyResult(distribution,config,'exact',tuple(selected),frozenset(R))
