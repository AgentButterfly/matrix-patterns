"""Step 5B: dynamic best-interval construction at every greedy iteration."""
from .hole_intervals import best_hole_interval
from .interval import GreedyResult, select_interval


def greedy_holes(distribution, hole_classes, config):
    R = set(distribution.positions)
    selected = []
    ordered = [hole_classes[key] for key in sorted(hole_classes)]
    for cls in ordered:
        if cls.residue_class.distribution != distribution:
            raise ValueError('hole class belongs to another distribution')
    while R:
        best, best_gain = None, 0.0
        for cls in ordered:
            search = best_hole_interval(cls,R,config)
            if search is not None and search.gain > best_gain:
                best, best_gain = search.interval,search.gain
        if best is None:
            break
        # Recompute marginal gain directly from the selected interval.
        selection = select_interval(best,R,config)
        if selection.gain <= 0:  # protect against floating-point roundoff
            break
        selected.append(selection)
        R.difference_update(best.occurrences)
    return GreedyResult(distribution,config,'holes',tuple(selected),frozenset(R))
