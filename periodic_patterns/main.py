"""Run from the repository root: python -m periodic_patterns.main [matrix.mtx].

Use prepare() and run_*() in a notebook to inspect every intermediate object.
"""
import argparse
from datetime import datetime
from tempfile import mkdtemp
from .reporting import (DIRECTIONS, MethodReport, matrix_properties, export_shared,
                        export_report, export_comparison)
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


@dataclass
class MatrixExperiment:
    """Result object for notebooks or a future benchmark runner."""
    name: str
    analysis: object
    config: Config
    directions: tuple
    reports: dict
    alpha_filter: int | None = None
    line_filter: int | None = None

    def save(self, root='results/matrices'):
        """Save a new run directory; never overwrite previous experiments."""
        base = Path(root) / self.name / f'b{self.config.b}'
        base.mkdir(parents=True, exist_ok=True)
        stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
        path = Path(mkdtemp(prefix=f'run_{stamp}_', dir=base))
        export_shared(path,self.analysis,self.name,self.config,self.directions,
                      self.alpha_filter,self.line_filter)
        for method, report in self.reports.items():
            export_report(path/method,report)
        if {'exact','holes'} <= self.reports.keys():
            export_comparison(path,self.reports['exact'],self.reports['holes'])
        return path


def run_experiment(A, config, name='matrix', directions=DIRECTIONS,
                   methods=('exact','holes'), alpha=None, line=None,
                   progress=True, show_rules=False):
    """Run unchanged greedy solvers, collect structured results, no file writes.

    Each event/line/direction is solved independently. Combined coverage is a
    2D coordinate union; combined cost keeps all independently selected rules.
    Filters leave unprocessed blocks in the residual, with full denominators.
    """
    directions = tuple(dict.fromkeys(directions))
    methods = tuple(dict.fromkeys(methods))
    if not directions or any(d not in DIRECTIONS for d in directions):
        raise ValueError('Expected at least one valid direction')
    if not methods or any(m not in ('exact','holes') for m in methods):
        raise ValueError('Expected exact and/or holes methods')
    analysis = construct_G(A,config.b)
    if alpha is not None and alpha not in analysis.events:
        raise ValueError(f'Event {alpha} does not exist in this partition')
    distributions = construct_D(analysis,directions)
    work = [(key,d) for key,d in distributions.items()
            if (alpha is None or key[0] == alpha) and (line is None or key[2] == line)]
    reports = {m:MethodReport(analysis,config,m,directions) for m in methods}
    if progress:
        print(f'Analyzing {len(work)} event/line distributions; methods: {", ".join(methods)}',flush=True)
    last_update = monotonic()
    for k, ((a,direction,ell), d) in enumerate(work,1):
        now = monotonic()
        if progress and (k == 1 or now-last_update >= 5):
            print(f'[{k}/{len(work)}] alpha={a}, direction={direction}, line={ell}, '
                  f'occurrences={len(d.positions)}',flush=True)
            last_update = now
        # No interval can be admissible with fewer than r_min actual hits.
        if len(d.positions) < config.r_min:
            continue
        prepared = prepare(d,config,methods)
        for method,report in reports.items():
            result = run_exact(prepared,config) if method=='exact' else run_holes(prepared,config)
            report.add_result(result)
            if show_rules:
                for sel in result.selected:
                    I = sel.interval
                    print(f'{method} alpha={a} {direction} line={ell}: '
                          f'tau={I.tau}, p={I.p}, r={I.r}, hits={I.actual_count}, '
                          f'holes={I.hole_count}, gain={sel.gain:g}')
    if progress:
        print(f'Completed {len(work)}/{len(work)} distributions.',flush=True)
    return MatrixExperiment(name,analysis,config,directions,reports,alpha,line)


def print_summary(experiment, path):
    def pct(v):
        return f'{v:.2%}' if v is not None else 'N/A'
    def val(v):
        return f'{v:g}' if v is not None else 'N/A'
    props = matrix_properties(experiment.analysis,experiment.name)
    print(f'\nMatrix: {props["matrix"]} ({props["family"]})')
    print(f'Dimensions: {props["rows"]} x {props["columns"]}; scalar nonzeros: {props["scalar_nonzeros"]}; '
          f'density: {pct(props["matrix_density"])}')
    print(f'Block size: {props["block_size"]}; grid: {props["block_rows"]} x {props["block_columns"]}; '
          f'distinct supports: {props["distinct_supports"]}')
    print(f'Blocks in repeated support classes: {props["repeated_support_blocks"]} '
          f'({pct(props["repeated_support_fraction"])})')
    for method, report in experiment.reports.items():
        s = report.summary()
        print(f'\n--- {method.upper()} ---')
        print(f'Baseline position cost: {val(s["baseline_cost"])}')
        print(f'{"Direction":12s} {"Covered":>10s} {"Coverage":>12s} {"Intervals":>10s} '
              f'{"Cost":>14s} {"Saving":>12s} {"Saving %":>12s}')
        for d in experiment.directions:
            print(f'{d:12s} {s[d+"_covered_blocks"]:10d} {pct(s[d+"_coverage"]):>12s} '
                  f'{s[d+"_intervals"]:10d} {val(s[d+"_cost"]):>14s} '
                  f'{val(s[d+"_absolute_saving"]):>12s} {pct(s[d+"_relative_saving"]):>12s}')
        print(f'{"Overall":12s} {s["overall_covered_blocks"]:10d} {pct(s["overall_coverage"]):>12s} '
              f'{s["total_intervals"]:10d} {val(s["combined_cost"]):>14s} '
              f'{val(s["combined_absolute_saving"]):>12s} {pct(s["combined_relative_saving"]):>12s}')
        print('Best coverage direction:',s['best_direction'] or 'N/A')
        print('Best cost direction:',s['best_cost_direction'] or 'N/A')
        print('Best representation by cost:',s['best_representation'] or 'N/A')
    if set(experiment.directions) != set(DIRECTIONS) or experiment.alpha_filter is not None or experiment.line_filter is not None:
        print('\nRestricted diagnostic run: full denominators; unprocessed blocks remain residual.')
    print('\nOverall cost retains all independent rules; not a joint optimization.')
    print('Detailed results:',path.resolve())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix',nargs='?',help='Matrix name or path; omit for toy matrix')
    parser.add_argument('--b',type=int,default=2,help='Manually selected block size')
    parser.add_argument('--r-min',type=int,default=3)
    parser.add_argument('--c-point',type=float,default=1)
    parser.add_argument('--c-rule',type=float,default=5)
    parser.add_argument('--c-hole',type=float,default=1)
    parser.add_argument('--p-max',type=int)
    parser.add_argument('--direction',choices=(*DIRECTIONS,'all'),default='all')
    parser.add_argument('--method',choices=('exact','holes','both'),default='both')
    parser.add_argument('--alpha',type=int,help='Diagnostic: only process this event ID')
    parser.add_argument('--line',type=int,help='Diagnostic: only process this line ID')
    parser.add_argument('--show-rules',action='store_true')
    parser.add_argument('--no-progress',action='store_true')
    parser.add_argument('--output-dir',type=Path,default=Path('results/matrices'),help='Root of experiment results')
    parser.add_argument('--matlab',help='Path to MATLAB executable')
    parser.add_argument('--no-download',action='store_true',help='Use local matrix files only')
    args = parser.parse_args()
    try:
        config = Config(args.b,args.r_min,args.c_point,args.c_rule,args.c_hole,args.p_max)
        if args.matrix:
            # Lazy import avoids circular import: block_selection uses main.load_matrix.
            from .block_selection import get_matrix, canonical_name, matrix_name_and_format
            A, source = get_matrix(args.matrix,matlab=args.matlab,allow_download=not args.no_download)
            name = canonical_name(matrix_name_and_format(source)[0])
        else:
            A, name = example_matrix(), 'toy'
        directions = DIRECTIONS if args.direction=='all' else (args.direction,)
        methods = ('exact','holes') if args.method=='both' else (args.method,)
        experiment = run_experiment(A,config,name,directions,methods,args.alpha,args.line,
                                    not args.no_progress,args.show_rules)
        path = experiment.save(args.output_dir)
        print_summary(experiment,path)
    except (OSError,ValueError,RuntimeError,ImportError) as exc:
        parser.exit(1,f'Error: {exc}\n')


if __name__ == '__main__':
    main()
