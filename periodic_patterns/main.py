"""Run from the repository root: python -m periodic_patterns.main [matrix.mtx].

Use prepare() and run_*() in a notebook to inspect every intermediate object.
"""
import argparse
from time import monotonic
from pathlib import Path
from dataclasses import dataclass
from scipy.io import mmread, loadmat
from scipy.sparse import coo_matrix, csc_matrix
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


def load_mat73(path):
    """Read common MATLAB v7.3 A or Problem.A, preserving sparse storage."""
    try:
        import h5py
    except ImportError as exc:
        raise ImportError('MATLAB v7.3 requires h5py: python -m pip install h5py') from exc
    import numpy as np

    with h5py.File(path, 'r') as f:
        def dereference(obj):
            # MATLAB scalar structs may store a field as an object reference.
            while isinstance(obj, h5py.Dataset) and h5py.check_dtype(ref=obj.dtype) is not None:
                refs = np.asarray(obj[()]).ravel()
                if len(refs) != 1 or not refs[0]:
                    raise ValueError('Expected one nonempty MATLAB object reference')
                obj = f[refs[0]]
            return obj

        def numeric(data):
            arr = np.asarray(data)
            if arr.dtype.names and {'real', 'imag'} <= set(arr.dtype.names):
                return arr['real'] + 1j * arr['imag']
            return arr

        if 'Problem' in f:
            problem = dereference(f['Problem'])
            obj = dereference(problem['A']) if isinstance(problem, h5py.Group) and 'A' in problem else None
        else:
            obj = None
        if obj is None and 'A' in f:
            obj = dereference(f['A'])
        if obj is None:
            raise ValueError('MAT file needs a matrix named A or Problem.A')
        if isinstance(obj, h5py.Group) and 'MATLAB_sparse' in obj.attrs:
            rows = int(np.asarray(obj.attrs['MATLAB_sparse']).item())
            indptr = np.asarray(obj['jc'][()]).ravel().astype(np.int64)
            indices = np.asarray(obj['ir'][()]).ravel().astype(np.int64) if 'ir' in obj else np.empty(0, dtype=np.int64)
            values = numeric(obj['data'][()]).ravel() if 'data' in obj else np.empty(0)
            return csc_matrix((values, indices, indptr), shape=(rows, len(indptr)-1))
        if isinstance(obj, h5py.Dataset):
            # MATLAB v7.3 stores dense array axes in reverse order.
            values = numeric(obj[()]).T
            if values.ndim == 2 and values.dtype.kind in 'biufc':
                return values
        raise ValueError('Unsupported MATLAB v7.3 matrix representation; use Matrix Market (.mtx) instead')


def load_matrix(path):
    """Matrix Market or common SuiteSparse MATLAB files (Problem.A or A)."""
    path = Path(path)
    if path.suffix.lower() == '.mtx' or path.name.lower().endswith('.mtx.gz'):
        return mmread(path)
    if path.suffix.lower() == '.mat':
        try:
            data = loadmat(path, simplify_cells=True)
        except NotImplementedError:
            return load_mat73(path)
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
    parser.add_argument('--no-progress',action='store_true',help='disable periodic progress messages')
    args = parser.parse_args()
    config = Config(args.b,args.r_min,args.c_point,args.c_rule,args.c_hole,args.p_max)
    A = load_matrix(args.matrix) if args.matrix else example_matrix()
    analysis = construct_G(A,config.b)
    D = construct_D(analysis, ('row','column','diagonal') if args.direction=='all' else args.direction)
    methods = ('exact','holes') if args.method=='both' else (args.method,)
    print(f'Matrix {analysis.matrix_shape}; block grid {analysis.grid_shape}; '
          f'{len(analysis.blocks)} occupied blocks; {len(analysis.events)} events', flush=True)
    totals = {}
    work = [(key, d) for key, d in D.items()
            if (args.alpha is None or key[0] == args.alpha)
            and (args.line is None or key[2] == args.line)]
    last_update = monotonic()
    if not args.no_progress:
        print(f'Analyzing {len(work)} event/line distributions; methods: {args.method}', flush=True)
    for index, ((alpha,direction,line), distribution) in enumerate(work, 1):
        now = monotonic()
        if not args.no_progress and (index == 1 or now-last_update >= 5):
            print(f'[{index}/{len(work)}] alpha={alpha}, direction={direction}, '
                  f'line={line}, occurrences={len(distribution.positions)}', flush=True)
            last_update = now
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
    if not args.no_progress:
        print(f'Completed {len(work)}/{len(work)} distributions.', flush=True)
    print('\nDirection / method: covered / occupied | rules | holes | proxy cost')
    for (direction,method),(n,covered,rules,holes,cost) in totals.items():
        print(f'{direction:8s} {method:5s}: {covered}/{n} ({covered/n:.2%}) | {rules} | {holes} | {cost:g}')

if __name__ == '__main__':
    main()
