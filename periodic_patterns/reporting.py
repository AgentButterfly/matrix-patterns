"""Statistics and exports for one matrix experiment. No periodicity search here.

Coverage/frequency/saving ratios are fractions, not percentages (1 = 100%).
All block coordinates and scan positions are 1-based. Diagonal line = j-i.
"""
from collections import defaultdict, Counter
from dataclasses import dataclass, field
from itertools import product
from math import isclose
from pathlib import Path
import csv
import json

DIRECTIONS = ('row', 'column', 'diagonal')
FAMILIES = ('bcspwr', 'bcsstk', 'can', 'dwt', 'gre', 'fs', 'nos', 'jagmesh')


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def union(sets):
    return set().union(*sets)


def best(values, minimize=False):
    if not values:
        return []
    target = (min if minimize else max)(values.values())
    return [k for k, v in values.items() if isclose(v, target, rel_tol=1e-12, abs_tol=1e-12)]


def label(values):
    return '|'.join(values)


def matrix_properties(analysis, name):
    m, n = analysis.matrix_shape
    M, N = analysis.grid_shape
    nnz = sum(len(block.bitmap) for block in analysis.blocks.values())
    repeated = sum(e.size for e in analysis.events.values() if e.size >= 2)
    return dict(matrix=name, family=next((f for f in FAMILIES if name.lower().startswith(f)), 'other'),
                rows=m, columns=n, scalar_nonzeros=nnz, matrix_density=ratio(nnz, m*n),
                block_size=analysis.b, block_rows=M, block_columns=N,
                distinct_supports=len(analysis.events), repeated_support_blocks=repeated,
                repeated_support_fraction=ratio(repeated, len(analysis.blocks)))


@dataclass
class Bucket:
    """Covered coordinates, selected rule count and hole count for one group."""
    covered: set = field(default_factory=set)
    intervals: int = 0
    holes: int = 0

    def add(self, coords, holes):
        self.covered.update(coords)
        self.intervals += 1
        self.holes += holes


@dataclass
class PeriodBucket:
    events: dict = field(default_factory=lambda: defaultdict(set))
    lines: set = field(default_factory=set)
    directions: Counter = field(default_factory=Counter)

    def add(self, alpha, direction, line, coords):
        self.events[alpha].update(coords)
        self.lines.add((direction, line))
        self.directions[direction] += 1


INTERVAL_FIELDS = ('interval_id', 'alpha', 'direction', 'line', 'tau', 'p', 'a', 'r', 'end',
                   'actual_occurrences', 'newly_covered', 'overlap', 'holes',
                   'selection_order', 'interval_cost', 'gain')


class MethodReport:
    """Collect solver outputs as they arrive, without retaining candidate intervals."""
    def __init__(self, analysis, config, method, directions):
        self.analysis = analysis
        self.config = config
        self.method = method
        self.directions = tuple(directions)
        self.by_event = defaultdict(Bucket)  # (alpha, direction)
        self.periods = defaultdict(PeriodBucket)
        self.interval_rows = []
        self.event_ids = defaultdict(list)
        self.event_periods = defaultdict(set)

    def add_result(self, result):
        d = result.distribution
        alpha, direction, line = d.alpha, d.direction, d.line
        if result.method != self.method or direction not in self.directions:
            raise ValueError('Result belongs to another method or direction')
        bucket = self.by_event[alpha, direction]
        for k, selection in enumerate(result.selected, 1):
            I = selection.interval
            coords = I.matched_blocks
            bucket.add(coords, I.hole_count)
            self.periods[I.p].add(alpha, direction, line, coords)
            interval_id = len(self.interval_rows) + 1
            self.event_ids[alpha].append(interval_id)
            self.event_periods[alpha].add(I.p)
            self.interval_rows.append(dict(interval_id=interval_id, alpha=alpha,
                direction=direction, line=line, tau=I.tau, p=I.p,
                a=I.tau % I.p, r=I.r, end=I.last, actual_occurrences=I.actual_count,
                newly_covered=len(selection.newly_covered), overlap=len(selection.overlap),
                holes=I.hole_count, selection_order=k,
                interval_cost=self.config.c_rule+self.config.c_hole*I.hole_count,
                gain=selection.gain))

    def event_buckets(self, alpha):
        return {d: self.by_event.get((alpha,d), Bucket()) for d in self.directions}

    def matrix_buckets(self):
        totals = {d: Bucket() for d in self.directions}
        for (alpha,d), bucket in self.by_event.items():
            total = totals[d]
            total.covered.update(bucket.covered)
            total.intervals += bucket.intervals
            total.holes += bucket.holes
        return totals

    def cost(self, n, covered, intervals, holes):
        c = self.config
        return c.c_rule*intervals + c.c_hole*holes + c.c_point*(n-covered)

    def metrics(self, n, buckets):
        """All directional and combined counts, coverage and representation cost.

        Combined = keep ALL independently selected rules, count residual once.
        Unanalyzed directions are blank, not measured zeros.
        """
        fields = {}
        counts, costs = {}, {}
        covered = union(b.covered for b in buckets.values())
        nr = sum(b.intervals for b in buckets.values())
        nh = sum(b.holes for b in buckets.values())
        for d in DIRECTIONS:
            b = buckets.get(d)
            if b is None:
                for key in ('covered_blocks', 'coverage', 'intervals', 'holes', 'cost'):
                    fields[f'{d}_{key}'] = None
                continue
            count = len(b.covered)
            counts[d] = count
            costs[d] = self.cost(n, count, b.intervals, b.holes)
            fields.update({f'{d}_covered_blocks': count, f'{d}_coverage': ratio(count,n),
                           f'{d}_intervals': b.intervals, f'{d}_holes': b.holes,
                           f'{d}_cost': costs[d]})
        fields.update(overall_covered_blocks=len(covered), overall_coverage=ratio(len(covered),n),
                      best_direction=label(best(counts)) if n else '', residual_blocks=n-len(covered),
                      total_intervals=nr, total_holes=nh, combined_cost=self.cost(n,len(covered),nr,nh),
                      baseline_cost=self.config.c_point*n)
        return fields, covered, counts, costs

    def summary(self):
        n = len(self.analysis.blocks)
        fields, covered, counts, costs = self.metrics(n, self.matrix_buckets())
        # Hole totals per event are retained (C28/C29), not as separate matrix fields.
        for key in (*[f'{d}_holes' for d in DIRECTIONS], 'total_holes'):
            fields.pop(key)
        fields['additional_coverage'] = ratio(len(covered)-max(counts.values(), default=0),n)
        baseline = fields['baseline_cost']
        for d in DIRECTIONS:
            saving = baseline-costs[d] if d in costs else None
            fields[f'{d}_absolute_saving'] = saving
            fields[f'{d}_relative_saving'] = ratio(saving,baseline) if saving is not None else None
        saving = baseline-fields['combined_cost']
        fields['combined_absolute_saving'] = saving
        fields['combined_relative_saving'] = ratio(saving,baseline)
        fields['best_cost_direction'] = label(best(costs, minimize=True)) if n else ''
        fields['best_representation'] = label(best({**costs, 'combined': fields['combined_cost']}, minimize=True)) if n else ''
        return fields

    def covered(self):
        return union(b.covered for b in self.by_event.values())

    def event_rows(self):
        n = len(self.analysis.blocks)
        for alpha, event in sorted(self.analysis.events.items()):
            fields, covered, _, _ = self.metrics(event.size, self.event_buckets(alpha))
            periods = sorted(self.event_periods.get(alpha, ()))
            yield dict(alpha=alpha, occurrences=event.size, frequency=ratio(event.size,n),
                       **fields, matrix_coverage_contribution=ratio(len(covered),n),
                       distinct_periods=json.dumps(periods), min_period=min(periods,default=None),
                       max_period=max(periods,default=None))

    def complementarity_rows(self):
        """Eight disjoint membership patterns (relative to analyzed directions)."""
        totals = self.matrix_buckets()
        counts = Counter(tuple(pos in totals[d].covered if d in totals else False for d in DIRECTIONS)
                         for pos in self.analysis.blocks)
        n = len(self.analysis.blocks)
        for flags in sorted(product((False,True), repeat=3), key=lambda x:(-sum(x),tuple(not f for f in x))):
            members = [d for d, yes in zip(DIRECTIONS, flags) if yes]
            category = '+'.join(members)
            if 0 < len(members) < len(DIRECTIONS):
                category += '_only'
            yield dict(category=category if members else 'not_covered',
                       row=int(flags[0]), column=int(flags[1]), diagonal=int(flags[2]),
                       blocks=counts[flags], fraction=ratio(counts[flags],n))

    def period_rows(self):
        n = len(self.analysis.blocks)
        for p, group in sorted(self.periods.items()):
            count = len(union(group.events.values()))
            yield dict(p=p, events=len(group.events), intervals=sum(group.directions.values()),
                       **{f'{d}_intervals': group.directions[d] if d in self.directions else None for d in DIRECTIONS},
                       covered_blocks=count, matrix_coverage=ratio(count,n), scan_lines=len(group.lines))

    def period_event_rows(self):
        for p, group in sorted(self.periods.items()):
            for alpha, coords in sorted(group.events.items()):
                yield dict(p=p, alpha=alpha, event_coverage=ratio(len(coords),self.analysis.events[alpha].size))

    def combined_period_rows(self):
        """One row per (period, event); period totals repeat across its events."""
        for totals in self.period_rows():
            group = self.periods[totals['p']]
            for alpha, coords in sorted(group.events.items()):
                yield dict(**totals, alpha=alpha,
                           event_coverage=ratio(len(coords), self.analysis.events[alpha].size))

    def event_interval_index(self):
        return {str(alpha): self.event_ids.get(alpha, []) for alpha in sorted(self.analysis.events)}


def write_csv(path, rows, fields=None):
    rows = iter(rows)
    first = next(rows, None)
    if fields is None:
        if first is None:
            raise ValueError('Explicit fields required for empty CSV')
        fields = tuple(first)
    with Path(path).open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        if first is not None:
            writer.writerow(first)
        writer.writerows(rows)


def write_json(path, data):
    with Path(path).open('w', encoding='utf-8') as f:
        json.dump(data, f, ensure_ascii=False, allow_nan=False, separators=(',', ':'))
        f.write('\n')


def event_fields():
    return ('alpha','occurrences','frequency',
            *(f'{d}_{key}' for d in DIRECTIONS for key in ('covered_blocks','coverage','intervals','holes','cost')),
            'overall_covered_blocks','overall_coverage','best_direction','residual_blocks',
            'total_intervals','total_holes','combined_cost','baseline_cost','matrix_coverage_contribution',
            'distinct_periods','min_period','max_period')


def export_report(path, report):
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    write_csv(path/'summary.csv', [report.summary()])
    write_csv(path/'events.csv', report.event_rows(), event_fields())
    write_csv(path/'intervals.csv', report.interval_rows, INTERVAL_FIELDS)
    write_csv(path/'complementarity.csv', report.complementarity_rows())
    write_csv(path/'periods.csv', report.combined_period_rows(),
              ('p','events','intervals','row_intervals','column_intervals','diagonal_intervals',
               'covered_blocks','matrix_coverage','scan_lines','alpha','event_coverage'))
    write_json(path/'event_intervals.json', report.event_interval_index())


def export_shared(path, analysis, name, config, directions, alpha=None, line=None):
    path = Path(path)
    write_csv(path/'matrix_properties.csv', [matrix_properties(analysis,name)])
    metadata = dict(r_min=config.r_min,c_point=config.c_point,c_rule=config.c_rule,
                    c_hole=config.c_hole,p_max=config.p_max,directions=list(directions))
    # Filters are recorded only for explicitly restricted diagnostic runs.
    if alpha is not None or line is not None:
        metadata['filters'] = dict(alpha=alpha,line=line)
    write_json(path/'configuration.json', metadata)
    # Sparse bitmap encoding includes dimensions so boundary supports can be reconstructed.
    # Shape is encoding metadata, not an additional C3 statistic.
    write_json(path/'event_details.json', {str(alpha): dict(
        bitmap=dict(shape=list(e.shape), nonzero_coordinates=e.bitmap),
        G=sorted(e.G)) for alpha,e in sorted(analysis.events.items())})


def export_comparison(path, exact, holes):
    e, h = exact.summary(), holes.summary()
    row = dict(exact_coverage=e['overall_coverage'], holes_coverage=h['overall_coverage'],
               combined_cost_difference=h['combined_cost']-e['combined_cost'],
               blocks_covered_by_both=len(exact.covered() & holes.covered()))
    for d in DIRECTIONS:
        a, b = e[f'{d}_cost'], h[f'{d}_cost']
        row[f'{d}_cost_difference'] = b-a if a is not None and b is not None else None
    write_csv(Path(path)/'comparison.csv',[row])
    def rows():
        for alpha, event in sorted(exact.analysis.events.items()):
            a = len(union(b.covered for b in exact.event_buckets(alpha).values()))
            b = len(union(b.covered for b in holes.event_buckets(alpha).values()))
            yield dict(alpha=alpha, coverage_difference=ratio(b-a,event.size))
    write_csv(Path(path)/'comparison_events.csv',rows(),('alpha','coverage_difference'))
