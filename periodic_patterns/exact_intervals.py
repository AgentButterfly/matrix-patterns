"""Step 4A: construct all maximal exact intervals once, without using costs."""
from .interval import Interval


def construct_exact_intervals(classes, r_min=3):
    intervals = []
    for key in sorted(classes):
        cls = classes[key]
        run = []
        for t in cls.positions:
            if run and t-run[-1] != cls.p:
                if len(run) >= r_min:
                    intervals.append(Interval(cls.distribution,cls.p,cls.a,tuple(run)))
                run = []
            run.append(t)
        if len(run) >= r_min:
            intervals.append(Interval(cls.distribution,cls.p,cls.a,tuple(run)))
    return intervals
