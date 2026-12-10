"""Aggregate existing periodicity exports. Never runs a periodicity solver.

Run: python -m periodic_patterns_benchmarks.benchmark --roots results/matrices [other_root ...]
Ratios in exported CSVs are fractions. Configurations are isolated.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime
import hashlib
import json
from pathlib import Path
import math
from tempfile import mkdtemp

import pandas as pd

DIRECTIONS = ('row', 'column', 'diagonal')
METHODS = ('exact', 'holes')
STRATEGIES = (*DIRECTIONS, 'combined')
BANDS = ('[0,30%)', '[30,60%)', '[60,90%)', '[90,100%]')
KEY = ['matrix', 'block_size', 'method']
CONFIG_FIELDS = ('r_min', 'c_point', 'c_rule', 'c_hole', 'p_max', 'directions')
CATEGORIES = ('row+column+diagonal', 'row+column_only', 'row+diagonal_only',
              'column+diagonal_only', 'row_only', 'column_only', 'diagonal_only', 'not_covered')


def close(a, b):
    return math.isclose(float(a), float(b), rel_tol=1e-10, abs_tol=1e-10)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def winners(values, minimize=False):
    values = {k: v for k, v in values.items() if pd.notna(v)}
    if not values:
        return ''
    target = (min if minimize else max)(values.values())
    return '|'.join(k for k, v in values.items() if close(v, target))


def coverage_band(x):
    if pd.isna(x):
        return 'undefined'
    require(-1e-10 <= x <= 1+1e-10, f'Invalid coverage {x}')
    return BANDS[0 if x < .3 else 1 if x < .6 else 2 if x < .9 else 3]


def one_row(path):
    frame = pd.read_csv(path, keep_default_na=False)
    require(len(frame) == 1, f'{path.name}: expected exactly one row')
    return frame.iloc[0].to_dict()


def read_json(path):
    return json.loads(path.read_text(encoding='utf-8'))


def configuration(path):
    c = read_json(path)
    require(not c.get('filters') or all(v is None for v in c['filters'].values()),
            'Restricted alpha/line diagnostic run')
    require(set(c['directions']) == set(DIRECTIONS), 'Not an all-direction run')
    normalized = {k: c[k] for k in CONFIG_FIELDS}
    normalized['directions'] = list(DIRECTIONS)
    for k in ('c_point','c_rule','c_hole'):
        normalized[k] = float(c[k])
    require(normalized['c_point'] > 0 and normalized['c_rule'] > 0 and normalized['c_hole'] >= 0,
            'Invalid costs')
    require(all(math.isfinite(normalized[k]) for k in ('c_point','c_rule','c_hole')), 'Nonfinite costs')
    normalized['r_min'] = int(c['r_min'])
    normalized['p_max'] = None if c['p_max'] is None else int(c['p_max'])
    identifier = hashlib.sha256(json.dumps(normalized, sort_keys=True).encode()).hexdigest()[:16]
    return identifier, normalized


def count_csv(path):
    with path.open(newline='', encoding='utf-8') as f:
        reader = csv.reader(f)
        header = next(reader)
        require(bool(header), f'{path.name}: empty header')
        n = 0
        for row in reader:
            require(len(row) == len(header), f'{path.name}: truncated row')
            n += 1
    return n


def validate_method(run, method, props, config, fingerprint):
    """Use exported counts to reject missing/truncated/inconsistent results.

    This is not a recomputation of rules or a guarantee against arbitrary corruption.
    """
    folder = run / method
    for filename in ('summary.csv', 'events.csv', 'intervals.csv', 'periods.csv',
                     'complementarity.csv', 'event_intervals.json'):
        require((folder / filename).is_file(), f'Missing {filename}')
    s = one_row(folder / 'summary.csv')
    events = pd.read_csv(folder / 'events.csv')
    comp = pd.read_csv(folder / 'complementarity.csv')
    n = int(s['overall_covered_blocks']) + int(s['residual_blocks'])
    require(n >= 0, 'Invalid occupied count')
    require(len(events) == int(props['distinct_supports']), 'Event count mismatch')
    require(events.alpha.is_unique, 'Duplicate event IDs')
    require(int(events.occurrences.sum()) == n, 'Event occurrences do not sum to occupied count')
    require((events.occurrences > 0).all(), 'Invalid event occurrence count')
    require(count_csv(folder / 'intervals.csv') == int(s['total_intervals']), 'Interval count mismatch')
    # Accept both versions, but validate deduplicated period totals.
    periods = pd.read_csv(folder / 'periods.csv')
    require(int(periods.drop_duplicates('p').intervals.sum()) == int(s['total_intervals']), 'Period interval totals mismatch')
    if 'alpha' not in periods.columns:
        require((folder/'period_events.csv').is_file(), 'Missing legacy period_events.csv')
        period_events = pd.read_csv(folder/'period_events.csv')
    else:
        period_events = periods
    require(not period_events[['p','alpha']].duplicated().any(), 'Duplicate period/event pair')
    require(set(period_events.p) == set(periods.p), 'Period/event export mismatch')
    require(set(period_events.alpha).issubset(set(events.alpha)), 'Unknown event in period export')
    require(period_events.groupby('p').alpha.nunique().to_dict() == periods.drop_duplicates('p').set_index('p').events.to_dict(), 'Period event count mismatch')
    idx = read_json(folder / 'event_intervals.json')
    require(set(idx) == set(events.alpha.astype(str)), 'Event interval index mismatch')
    require(sum(len(x) for x in idx.values()) == int(s['total_intervals']), 'Incomplete interval index')
    require(len(comp) == 8 and len(comp[['row','column','diagonal']].drop_duplicates()) == 8,
            'Expected eight distinct complementarity categories')
    require(comp[['row','column','diagonal']].isin([0,1]).all().all(), 'Invalid membership flags')
    require((comp.blocks >= 0).all() and int(comp.blocks.sum()) == n, 'Invalid complementarity counts')
    # Normalize using flags, not the old/new spelling of category.
    def category(row):
        names = [d for d in DIRECTIONS if row[d]]
        return '+'.join(names) + ('_only' if len(names) < 3 else '') if names else 'not_covered'
    comp['category'] = comp.apply(category, axis=1)
    if n:
        require(all(close(a,b/n) for a,b in zip(comp.fraction,comp.blocks)), 'Complementarity fractions mismatch')
        require(all(close(a,b/n) for a,b in zip(events.frequency,events.occurrences)), 'Event frequencies mismatch')
    else:
        comp['fraction'] = float('nan')
    require(close(s['baseline_cost'], config['c_point'] * n), 'Baseline cost mismatch')
    for d in (*DIRECTIONS, 'overall'):
        covered = int(s[f'{d}_covered_blocks'])
        membership = comp[d].eq(1) if d != 'overall' else comp[list(DIRECTIONS)].any(axis=1)
        require(0 <= covered <= n and covered == int(comp.loc[membership,'blocks'].sum()),
                f'{d}: coverage count mismatch')
        require(covered == int(events[f'{d}_covered_blocks'].sum()), f'{d}: event coverage count mismatch')
        require((events[f'{d}_covered_blocks'].between(0,events.occurrences)).all(), f'{d}: invalid event coverage')
        require(all(close(a,b/c) for a,b,c in zip(events[f'{d}_coverage'],events[f'{d}_covered_blocks'],events.occurrences)), f'{d}: event fractions mismatch')
        if n:
            require(close(s[f'{d}_coverage'], covered/n), f'{d}: coverage fraction mismatch')
        else:
            s[f'{d}_coverage'] = float('nan')
    require(int(s['total_intervals']) == sum(int(s[f'{d}_intervals']) for d in DIRECTIONS), 'Total intervals mismatch')
    require(close(s['additional_coverage'], s['overall_coverage'] - max(s[f'{d}_coverage'] for d in DIRECTIONS)) if n else True, 'Additional coverage mismatch')
    if not n:
        s['additional_coverage'] = float('nan')
    for d in STRATEGIES:
        cost = float(s[f'{d}_cost'])
        require(math.isfinite(cost) and cost >= 0, f'{d}: invalid cost')
        saving = float(s['baseline_cost']) - cost
        require(close(s[f'{d}_absolute_saving'], saving), f'{d}: saving mismatch')
        if n:
            require(close(s[f'{d}_relative_saving'], saving / float(s['baseline_cost'])), f'{d}: relative saving mismatch')
        else:
            s[f'{d}_relative_saving'] = float('nan')
    # Ensure saved event cost totals agree with matrix cost.
    for d in STRATEGIES:
        require(close(events[f'{d}_cost'].sum(), s[f'{d}_cost']), f'{d}: event cost mismatch')
    require(int(events.total_intervals.sum()) == int(s['total_intervals']), 'Event interval totals mismatch')
    if n:
        require(close(events.matrix_coverage_contribution.sum(), s['overall_coverage']), 'Event contribution mismatch')
    master = dict(matrix=str(props['matrix']), family=str(props['family']), block_size=int(props['block_size']),
                  method=method, distinct_supports=int(props['distinct_supports']),
                  **s, detail_path=str(folder.resolve()), run_path=str(run.resolve()),
                  partition_fingerprint=fingerprint)
    # Rebuild contribution fields from counts (no double-counting between directions).
    event_cols = ['alpha','occurrences','frequency', *(f'{d}_coverage' for d in DIRECTIONS), 'overall_coverage']
    e = events[event_cols].copy()
    for d in (*DIRECTIONS, 'overall'):
        e[f'{d}_contribution'] = events[f'{d}_covered_blocks'] / n if n else float('nan')
    for k in reversed(KEY):
        e.insert(0,k,master[k])
        comp.insert(0,k,master[k])
    return master, e, comp


def collect(roots, include_toy=False):
    """Return groups of deduplicated full experiments and an audit log."""
    groups, audit = {}, []
    paths = sorted({p.resolve() for root in roots for p in [Path(root), *Path(root).rglob('run_*')]
                    if p.is_dir() and p.name.startswith('run_')})
    for run in paths:
        def log(status, reason, method=''):
            audit.append(dict(run_path=str(run), method=method, status=status, reason=str(reason)))
        try:
            cid, config = configuration(run/'configuration.json')
            props = one_row(run/'matrix_properties.csv')
            if str(props['matrix']) == 'toy' and not include_toy:
                log('excluded', 'Built-in synthetic example (use --include-toy to include)')
                continue
            # Event details are used only for identity/consistency, not to rerun algorithms.
            raw = (run/'event_details.json').read_bytes()
            details = json.loads(raw)
            require(len(details) == int(props['distinct_supports']), 'Incomplete event details')
            # Canonical JSON, rather than raw bytes: Windows CRLF and Linux LF
            # must identify the same support partition.
            canonical = json.dumps(details, sort_keys=True, separators=(',', ':')).encode()
            shape = {k:int(props[k]) for k in ('rows','columns','scalar_nonzeros','block_size')}
            fingerprint = hashlib.sha256(canonical + json.dumps(shape, sort_keys=True).encode()).hexdigest()
            group = groups.setdefault(cid, dict(config=config, records={}))
        except (OSError, ValueError, KeyError, TypeError, StopIteration, AttributeError, OverflowError, pd.errors.ParserError) as exc:
            log('excluded', exc)
            continue
        if not any((run/m).is_dir() for m in METHODS):
            log('excluded', 'No method reports')
        for method in METHODS:
            if not (run/method).exists():
                continue
            try:
                record = validate_method(run, method, props, config, fingerprint)
                require(set(details) == set(record[1].alpha.astype(str)), 'Event IDs differ from shared details')
                require(all(len(details[str(a)]['G']) == n for a,n in zip(record[1].alpha, record[1].occurrences)), 'Event coordinate counts mismatch')
            except (OSError, ValueError, KeyError, TypeError, StopIteration, AttributeError, OverflowError, pd.errors.ParserError) as exc:
                log('excluded', exc, method)
                continue
            key = tuple(record[0][k] for k in KEY)
            previous = group['records'].get(key)
            # Timestamp in run directory, rather than file mtime (which changes on copying).
            order = (run.name, str(run))
            if previous:
                prev_path = Path(previous[0]['run_path'])
                prev_order = (prev_path.name, str(prev_path))
                mismatch = previous[0]['partition_fingerprint'] != fingerprint
                reason = 'Duplicate experiment; latest run name retained' + ('; WARNING: partition fingerprints differ' if mismatch else '')
                if order <= prev_order:
                    log('duplicate', reason, method)
                    continue
                audit.append(dict(run_path=str(prev_path),method=method,status='duplicate',reason=reason))
            group['records'][key] = record
    result = {}
    for cid, group in groups.items():
        records = [v for _,v in sorted(group['records'].items())]
        if records:
            # Explicit audit warning for incompatible partitions that cannot be paired.
            by_pair = {}
            for r in records:
                row = r[0]
                by_pair.setdefault((row['matrix'],row['block_size']),{})[row['method']] = row
            for pair, methods in by_pair.items():
                if len(methods)==2 and methods['exact']['partition_fingerprint'] != methods['holes']['partition_fingerprint']:
                    audit.append(dict(run_path=methods['holes']['run_path'],method='holes',status='unpaired',reason=f'{pair}: exact and holes support partitions differ; no paired comparison'))
            result[cid] = (group['config'], pd.DataFrame([r[0] for r in records]),
                           pd.concat([r[1] for r in records], ignore_index=True),
                           pd.concat([r[2] for r in records], ignore_index=True))
    return result, pd.DataFrame(audit, columns=['run_path','method','status','reason'])


def matrix_best(master):
    rows = []
    for (matrix,method), g in master.groupby(['matrix','method'], sort=True):
        valid = g.dropna(subset=['overall_coverage'])
        if valid.empty:
            ties = g.sort_values('block_size'); maximum = float('nan')
        else:
            maximum = valid.overall_coverage.max()
            ties = valid[valid.overall_coverage.map(lambda x: close(x, maximum))].sort_values('block_size')
        selected = ties.iloc[0]
        rows.append(dict(matrix=matrix, family=selected.family, method=method,
                         block_size=selected.block_size, tied_best_block_sizes='|'.join(ties.block_size.astype(str)) if pd.notna(maximum) else '',
                         overall_coverage=maximum, coverage_class=coverage_band(maximum),
                         detail_path=selected.detail_path))
    return pd.DataFrame(rows, columns=['matrix','family','method','block_size','tied_best_block_sizes','overall_coverage','coverage_class','detail_path'])


def class_counts(frame):
    rows=[]
    for method, g in frame.groupby('method'):
        valid = g[g.coverage_class != 'undefined']
        for band in (*BANDS, 'undefined'):
            m = g[g.coverage_class == band]
            rows.append(dict(method=method,coverage_class=band,count=len(m),
                             fraction=len(m)/len(g) if len(g) else None,
                             classified_count=len(valid), total_count=len(g)))
    return pd.DataFrame(rows,columns=['method','coverage_class','count','fraction','classified_count','total_count'])


def compare_methods(master):
    """Pair only matching matrix, block size, configuration (caller) and partition."""
    e = master[master.method == 'exact'].drop(columns='method')
    h = master[master.method == 'holes'].drop(columns='method')
    paired = e.merge(h,on=['matrix','block_size','partition_fingerprint'],suffixes=('_exact','_holes'),validate='one_to_one')
    cols=['matrix','block_size','partition_fingerprint']
    out=paired[cols].copy()
    for field in [*(f'{d}_coverage' for d in (*DIRECTIONS,'overall')),
                  *(f'{d}_intervals' for d in DIRECTIONS), 'total_intervals',
                  *(f'{d}_cost' for d in STRATEGIES), *(f'{d}_relative_saving' for d in STRATEGIES)]:
        for method in METHODS:
            out[f'{field}_{method}']=paired[f'{field}_{method}']
        out[f'{field}_difference']=out[f'{field}_holes']-out[f'{field}_exact']
    for method in METHODS:
        out[f'detail_path_{method}']=paired[f'detail_path_{method}']
    return out


def sign_counts(s):
    s=s.dropna()
    equal=s.map(lambda x:close(x,0))
    return dict(holes_better=int(((s>0)&~equal).sum()), exact_better=int(((s<0)&~equal).sum()), equal=int(equal.sum()))


def aggregate(master, events, complementarity):
    """Build all agreed tables from one configuration, optionally filtered.

    Used by the CLI and dashboard. No median, standard deviation or weighted cost saving.
    """
    master=master.copy()
    master['coverage_class']=master.overall_coverage.map(coverage_band)
    best=matrix_best(master)
    info=pd.DataFrame([dict(distinct_matrices=master.matrix.nunique(), matrix_block_pairs=len(master[['matrix','block_size']].drop_duplicates()))])
    tested=master[['matrix','block_size']].drop_duplicates().sort_values(['matrix','block_size'])
    coverage_stats=[]; directions=[]; comp_summary=[]; comp_categories=[]; costs=[]; cost_rank=[]; extra_rank=[]
    for method,g in master.groupby('method'):
        for level, frame in [('pair',g),('matrix',best[best.method==method])]:
            x=frame.overall_coverage
            coverage_stats.append(dict(method=method,level=level,mean_coverage=x.mean(),min_coverage=x.min(),max_coverage=x.max()))
        nb=g.overall_covered_blocks+g.residual_blocks
        means={d:g[f'{d}_coverage'].mean() for d in DIRECTIONS}
        weighted={d:g[f'{d}_covered_blocks'].sum()/nb.sum() if nb.sum() else float('nan') for d in DIRECTIONS}
        win={d:int(g.best_direction.astype('string').fillna('').str.split('|',regex=False).map(lambda x:d in x).sum()) for d in DIRECTIONS}
        for d in DIRECTIONS:
            directions.append(dict(method=method,direction=d,mean_coverage=means[d],weighted_coverage=weighted[d],wins=win[d],
                best_by_mean=winners(means),best_by_weighted=winners(weighted),best_by_wins=winners(win) if g.overall_coverage.notna().any() else ''))
        c=complementarity[complementarity.method==method]
        fractions=c.groupby('category').fraction.mean().reindex(CATEGORIES)
        for category,value in fractions.items():
            comp_categories.append(dict(method=method,category=category,mean_fraction=value))
        count_flags=c[['row','column','diagonal']].sum(axis=1)
        # Sum the three exclusive pair fractions per experiment, then average.
        exactly_two=c[count_flags==2].groupby(['matrix','block_size']).fraction.sum(min_count=1).mean()
        extra=g.additional_coverage
        zero=extra.notna() & extra.fillna(1).map(lambda x:close(x,0))
        comp_summary.append(dict(method=method,mean_additional_coverage=extra.mean(),max_additional_coverage=extra.max(),
                                 one_direction_sufficient=int(zero.sum()),mean_exactly_two=exactly_two,
                                 mean_all_three=fractions['row+column+diagonal'],mean_uncovered=fractions['not_covered']))
        extra_rank.append(g[['matrix','block_size','method','additional_coverage','best_direction','detail_path']].sort_values('additional_coverage',ascending=False))
        directional_cost=g[[f'{d}_cost' for d in DIRECTIONS]].min(axis=1)
        combined=g.combined_relative_saving.dropna()
        strategy_means={d:g[f'{d}_relative_saving'].mean() for d in STRATEGIES}
        strategy_wins={d:int(g.best_representation.astype('string').fillna('').str.split('|',regex=False).map(lambda x:d in x).sum()) for d in STRATEGIES}
        for d in STRATEGIES:
            ss=g[f'{d}_relative_saving']
            costs.append(dict(method=method,strategy=d,mean_saving=ss.mean(),max_saving=ss.max(),min_saving=ss.min(),
                              total_baseline_cost=g.baseline_cost.sum(),total_representation_cost=g[f'{d}_cost'].sum(),wins=strategy_wins[d],
                              best_by_mean=winners(strategy_means),best_by_wins=winners(strategy_wins) if len(combined) else '',
                              positive_combined_count=int((combined>1e-10).sum()) if d=='combined' else None,
                              negative_combined_count=int((combined< -1e-10).sum()) if d=='combined' else None,
                              combined_cheaper_than_best_direction=int(((g.combined_cost<directional_cost)&~(g.combined_cost-directional_cost).map(lambda x:close(x,0))).sum()) if d=='combined' else None))
            ranked=g[['matrix','block_size','method','detail_path',f'{d}_relative_saving']].rename(columns={f'{d}_relative_saving':'relative_saving'})
            cost_rank.append(ranked.assign(strategy=d).sort_values('relative_saving',ascending=False))
    paired=compare_methods(master)
    comparisons=[]
    for scope in (*DIRECTIONS,'overall'):
        d=scope if scope!='overall' else 'combined'
        cov=paired[f'{scope}_coverage_difference']; saving=paired[f'{d}_relative_saving_difference']
        comparisons.append(dict(scope=scope,paired_count=len(paired),
           exact_mean_coverage=paired[f'{scope}_coverage_exact'].mean(),holes_mean_coverage=paired[f'{scope}_coverage_holes'].mean(),mean_coverage_difference=cov.mean(),
           **{f'coverage_{k}':v for k,v in sign_counts(cov).items()},
           mean_interval_difference=paired[f'{scope if scope!="overall" else "total"}_intervals_difference'].mean(),
           mean_cost_difference=paired[f'{d}_cost_difference'].mean(),
           **{f'saving_{k}':v for k,v in sign_counts(saving).items()}))
    ev=events.sort_values(KEY+['overall_contribution','alpha'],ascending=[True,True,True,False,True]).copy()
    ev['overall_contribution']=pd.to_numeric(ev.overall_contribution,errors='raise').astype(float)
    by=ev.groupby(KEY,sort=False)
    ev['rank']=by.cumcount()+1
    ev['cumulative_contribution']=by.overall_contribution.cumsum()
    cumulative=ev[KEY+['rank','alpha','overall_contribution','cumulative_contribution']]
    # Include empty partitions (zero events).
    evsummary=master[KEY+['distinct_supports','detail_path']].merge(by.overall_contribution.max().rename('max_event_contribution').reset_index(),on=KEY,how='left')
    return dict(benchmark_information=info,tested_pairs=tested,all_experiments=master,
                matrix_summary=best,coverage_classes=class_counts(master),matrix_coverage_classes=class_counts(best),
                coverage_statistics=pd.DataFrame(coverage_stats),direction_summary=pd.DataFrame(directions),
                complementarity_summary=pd.DataFrame(comp_summary),complementarity_categories=pd.DataFrame(comp_categories),
                all_complementarity=complementarity,additional_coverage_ranking=pd.concat(extra_rank,ignore_index=True) if extra_rank else pd.DataFrame(),
                cost_summary=pd.DataFrame(costs),cost_ranking=pd.concat(cost_rank,ignore_index=True) if cost_rank else pd.DataFrame(),
                algorithm_comparison=paired,algorithm_comparison_summary=pd.DataFrame(comparisons),
                all_events=ev,event_contribution_summary=evsummary,cumulative_event_contributions=cumulative)


def build(roots, output='results/benchmark', include_toy=False):
    roots=[Path(p).expanduser().resolve() for p in roots]
    for root in roots:
        require(root.is_dir(),f'Results root does not exist: {root}')
    groups,audit=collect(roots,include_toy)
    output=Path(output).resolve(); output.mkdir(parents=True,exist_ok=True)
    snapshot=Path(mkdtemp(prefix=datetime.now().strftime('snapshot_%Y%m%d_%H%M%S_'),dir=output))
    audit.to_csv(snapshot/'audit.csv',index=False)
    manifest={'snapshot':snapshot.name,'roots':[str(r) for r in roots],'configurations':[]}
    for cid,(config,m,e,c) in sorted(groups.items()):
        folder=snapshot/cid; folder.mkdir()
        for name,df in aggregate(m,e,c).items():
            df.to_csv(folder/f'{name}.csv',index=False)
        (folder/'configuration.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
        manifest['configurations'].append(dict(id=cid,config=config,experiments=len(m),matrices=int(m.matrix.nunique())))
    # Publish only after all tables have been written; previous snapshots remain intact.
    temporary=output/'manifest.tmp.json'
    temporary.write_text(json.dumps(manifest,indent=2),encoding='utf-8')
    temporary.replace(output/'manifest.json')
    return manifest


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--roots',nargs='+',default=['results/matrices'],help='One or more result directories, searched recursively')
    p.add_argument('--output-dir',default='results/benchmark')
    p.add_argument('--include-toy',action='store_true')
    a=p.parse_args()
    try:
        manifest=build(a.roots,a.output_dir,a.include_toy)
    except (OSError,ValueError) as exc:
        p.exit(1,f'Error: {exc}\n')
    print(f'Benchmark snapshot: {Path(a.output_dir)/manifest["snapshot"]}')
    for c in manifest['configurations']:
        print(f'{c["id"]}: {c["experiments"]} method results, {c["matrices"]} matrices; {c["config"]}')
    if not manifest['configurations']:
        print('No eligible experiments found. See audit.csv and verify --roots.')
    print('Audit: audit.csv (excluded and duplicate runs).')

if __name__=='__main__':
    main()
