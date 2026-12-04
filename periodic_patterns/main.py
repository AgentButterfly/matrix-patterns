"""Run from the repository root: python -m periodic_patterns.main [matrix.mtx].

Use prepare() and run_*() in a notebook to inspect every intermediate object.
"""
import argparse
from pathlib import Path
from dataclasses import dataclass
from scipy.io import mmread, loadmat
from scipy.sparse import coo_matrix
from . import (Config, construct_G, construct_D, candidate_periods,
               construct_residue_classes, construct_exact_intervals,
               construct_hole_prefix, greedy_exact, greedy_holes)

@dataclass
class PreparedDistribution:
    distribution: object
    P_exact: tuple
    P_holes: tuple
    exact_classes: dict
    hole_classes: dict
    exact_intervals: list


def prepare(distribution, config, methods=('exact','holes')):
    """Explicit static steps, returned rather than hidden inside greedy solvers."""
    P_exact = candidate_periods(distribution,config,'exact') if 'exact' in methods else ()
    P_holes = candidate_periods(distribution,config,'holes') if 'holes' in methods else ()
    exact_classes = construct_residue_classes(distribution,P_exact)
    hole_residues = construct_residue_classes(distribution,P_holes)
    exact_intervals = construct_exact_intervals(exact_classes,config.r_min)
    hole_classes = {key: construct_hole_prefix(cls) for key,cls in hole_residues.items()
                    if len(cls.positions) >= config.r_min}
    return PreparedDistribution(distribution,P_exact,P_holes,exact_classes,hole_classes,exact_intervals)


def run_exact(prepared, config):
    return greedy_exact(prepared.distribution,prepared.exact_intervals,config)


def run_holes(prepared, config):
    return greedy_holes(prepared.distribution,prepared.hole_classes,config)


def load_matrix(path):
    """Matrix Market or common SuiteSparse MATLAB files (Problem.A or A)."""
    path = Path(path)
    if path.suffix.lower() == '.mtx' or path.name.lower().endswith('.mtx.gz'):
        return mmread(path)
    if path.suffix.lower() == '.mat':
        data = loadmat(path, simplify_cells=True)
        problem = data.get('Problem')
        if isinstance(problem,dict) and 'A' in problem:
            return problem['A']
        if 'A' in data:
            return data['A']
        raise ValueError('MAT file needs a matrix named A or Problem.A')
    raise ValueError('expected .mtx, .mtx.gz or .mat')


def example_matrix():
    """A 22x26 matrix with identical 2x2 diagonal-support blocks on offset +2."""
    rows, cols = [], []
    for i in (1,2,3,5,6,7,8,9,10):
        j = i+2
        for x in (0,1):
            rows.append(2*(i-1)+x)
            cols.append(2*(j-1)+x)
    return coo_matrix(([1]*len(rows),(rows,cols)),shape=(22,26))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix',nargs='?',help='Matrix Market or MAT path; omit for toy matrix')
    parser.add_argument('--b',type=int,default=2)
    parser.add_argument('--r-min',type=int,default=3)
    parser.add_argument('--c-point',type=float,default=1)
    parser.add_argument('--c-rule',type=float,default=5)
    parser.add_argument('--c-hole',type=float,default=1)
    parser.add_argument('--p-max',type=int)
    parser.add_argument('--direction',choices=('row','column','diagonal','all'),default='all')
    parser.add_argument('--method',choices=('exact','holes','both'),default='both')
    parser.add_argument('--alpha',type=int,help='only inspect this event ID')
    parser.add_argument('--line',type=int,help='only inspect this line ID')
    parser.add_argument('--show-rules',action='store_true')
    args = parser.parse_args()
    config = Config(args.b,args.r_min,args.c_point,args.c_rule,args.c_hole,args.p_max)
    A = load_matrix(args.matrix) if args.matrix else example_matrix()
    analysis = construct_G(A,config.b)
    D = construct_D(analysis, ('row','column','diagonal') if args.direction=='all' else args.direction)
    methods = ('exact','holes') if args.method=='both' else (args.method,)
    print(f'Matrix {analysis.matrix_shape}; block grid {analysis.grid_shape}; '
          f'{len(analysis.blocks)} occupied blocks; {len(analysis.events)} events')
    totals = {}
    for (alpha,direction,line), distribution in D.items():
        if args.alpha is not None and alpha != args.alpha or args.line is not None and line != args.line:
            continue
        prepared = prepare(distribution,config,methods)
        for method in methods:
            result = run_exact(prepared,config) if method=='exact' else run_holes(prepared,config)
            key = direction,method
            total = totals.setdefault(key,[0,0,0,0,0.0])
            total[0] += len(distribution.positions)
            total[1] += len(result.covered)
            total[2] += len(result.selected)
            total[3] += result.hole_count
            total[4] += result.representation_cost
            if args.show_rules and result.selected:
                print(f'\nalpha={alpha}, direction={direction}, line={line}, method={method}')
                for s in result.selected:
                    I = s.interval
                    print(f'  tau={I.tau}, p={I.p}, r={I.r}, gain={s.gain:g}')
                    print(f'  hits={I.occurrences}, holes={I.holes}, new={s.newly_covered}')
    print('\nDirection / method: covered / occupied | rules | holes | proxy cost')
    for (direction,method),(n,covered,rules,holes,cost) in totals.items():
        print(f'{direction:8s} {method:5s}: {covered}/{n} ({covered/n:.2%}) | {rules} | {holes} | {cost:g}')

if __name__ == '__main__':
    main()
