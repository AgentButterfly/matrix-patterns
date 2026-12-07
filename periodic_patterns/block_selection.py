"""Initial block-size screening; no periodicity detection.

Place in periodic_patterns/ and run from the repository root:
    python -m periodic_patterns.block_selection bcsstk03
    python -m periodic_patterns.block_selection data/raw/HB/bcsstk03.mtx
"""
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from time import perf_counter
import argparse
import csv
import os
import re
import shutil
import subprocess
import sys

import numpy as np
from scipy.sparse import coo_matrix

from .main import load_matrix

SMALL_THRESHOLD = 1000
SMALL_DIVISOR = 4
LARGE_DIVISOR = 10


REPO_ROOT = Path(__file__).resolve().parent.parent
MATRIX_FORMATS = ('.mtx', '.mat', '.mtx.gz')


def matrix_name_and_format(path):
    """Return the file's logical name and recognized extension (if supplied)."""
    filename = Path(path).name
    for suffix in MATRIX_FORMATS:
        if filename.lower().endswith(suffix):
            return filename[:-len(suffix)], suffix
    if Path(filename).suffix:
        raise ValueError(f'Unsupported matrix format: {filename}. Use .mat, .mtx or .mtx.gz.')
    return filename, None


def canonical_name(name):
    """Match NIST double underscores with the usual SuiteSparse names."""
    return re.sub(r'_+', '_', re.sub(r'\s+', '_', name.strip().lower()))


def find_local_files(request, repo_root=REPO_ROOT):
    """Explicit path first, then sibling formats, then the repository data tree."""
    request = Path(request).expanduser()
    name, requested_format = matrix_name_and_format(request)
    formats = ([requested_format] if requested_format else []) + [
        fmt for fmt in MATRIX_FORMATS if fmt != requested_format]
    roots = [request.parent, repo_root / 'data' / 'raw' / 'HB']
    found = []
    seen = set()

    def add(path):
        if path.is_file():
            key = path.resolve()
            if key not in seen:
                seen.add(key)
                found.append(key)

    if requested_format:
        add(request)
    for folder in roots:
        for fmt in formats:
            add(folder / (name + fmt))
            add(folder / (canonical_name(name) + fmt))
    data = repo_root / 'data'
    if data.is_dir():
        matches = []
        for path in data.rglob('*'):
            if not path.is_file() or not any(path.name.lower().endswith(f) for f in MATRIX_FORMATS):
                continue
            candidate_name, fmt = matrix_name_and_format(path)
            if canonical_name(candidate_name) == canonical_name(name):
                matches.append((formats.index(fmt), str(path).lower(), str(path), path))
        for _, _, _, path in sorted(matches):
            add(path)
    return found


def find_matlab(executable=None):
    """Allow an explicit executable, PATH, or a typical Windows installation."""
    if executable:
        path = shutil.which(str(executable)) or (str(executable) if Path(executable).is_file() else None)
        if path:
            return path
        raise FileNotFoundError(f'MATLAB executable not found: {executable}')
    path = shutil.which('matlab')
    if path:
        return path
    if os.name == 'nt':
        for root in dict.fromkeys([os.environ.get('ProgramFiles', r'C:\Program Files'),
                                   os.environ.get('ProgramW6432', r'C:\Program Files')]):
            installations = sorted(Path(root).glob('MATLAB/R*/bin/matlab.exe'), reverse=True)
            if installations:
                return str(installations[0])
    raise FileNotFoundError('MATLAB not found. Use --matlab "path/to/matlab.exe" or add MATLAB to PATH.')


def download_with_matlab(name, repo_root=REPO_ROOT, matlab=None):
    """Call the existing MATLAB downloader for exactly one missing matrix."""
    name = canonical_name(name)
    if not re.fullmatch(r'[a-z0-9_]+', name):
        raise ValueError(f'Invalid matrix name for NIST download: {name}')
    script = repo_root / 'scripts' / 'download_data.m'
    if not script.is_file():
        raise FileNotFoundError(f'MATLAB downloader not found: {script}')
    executable = find_matlab(matlab)
    env = os.environ.copy()
    env['PERIODIC_MATRIX_NAME'] = name
    # Escape MATLAB string literals; subprocess does not invoke a shell.
    script_literal = str(script.resolve()).replace("'", "''")
    print(f'Matrix {name} not found locally. Starting MATLAB download from NIST...', flush=True)
    process = subprocess.run([executable, '-batch', f"run('{script_literal}')"],
                             cwd=repo_root, env=env, check=False)
    destination = repo_root / 'data' / 'raw' / 'HB' / (name + '.mtx')
    if not destination.is_file():
        raise RuntimeError(f'MATLAB did not download {name} (exit code {process.returncode}). '
                           'Check the MATLAB/NIST messages above; the matrix may not be available.')
    if process.returncode:
        print(f'Warning: MATLAB exited with code {process.returncode}, but an MTX file exists; '
              'attempting to validate it with Python.', file=sys.stderr, flush=True)
    return destination


def get_matrix(request, repo_root=REPO_ROOT, matlab=None, allow_download=True):
    """Return (loaded matrix, actual path). Never overwrite existing files.

    If a local file cannot be read, try alternate local formats first.
    Download only when no matching local file exists.
    """
    name, _ = matrix_name_and_format(request)
    paths = find_local_files(request, repo_root)
    if not paths:
        if not allow_download:
            raise FileNotFoundError(f'Matrix {name} not found locally (automatic download disabled).')
        paths = [download_with_matlab(name, repo_root, matlab)]
    errors = []
    for path in paths:
        try:
            A = load_matrix(path)
            if len(A.shape) != 2 or A.dtype.kind not in 'biufc':
                raise ValueError('Expected a two-dimensional numeric matrix')
        except Exception as exc:
            errors.append(f'{path}: {type(exc).__name__}: {exc}')
            print(f'Could not read {path}: {exc}', file=sys.stderr, flush=True)
            continue
        print(f'Using matrix file: {path}', flush=True)
        return A, path
    raise RuntimeError('No readable matrix file found. Existing files were not overwritten.\n' + '\n'.join(errors))


@dataclass(frozen=True)
class SupportCount:
    b: int
    occupied_blocks: int
    distinct_supports: int
    seconds: float

    @property
    def supports_per_b(self):
        return self.distinct_supports / self.b

    @property
    def support_redundancy(self):
        """Q(b): fraction of occurrences beyond one per support class.

        Undefined (None) if there are no occupied blocks.
        """
        if self.occupied_blocks == 0:
            return None
        return (self.occupied_blocks - self.distinct_supports) / self.occupied_blocks


@dataclass
class BlockSelection:
    shape: tuple
    nnz: int
    half_bandwidth: int
    dimension_limit: int
    b_max: int
    candidates: list
    b1: int | None
    b2: int | None
    seconds: float


class BlockSizeScreen:
    """Store the sparse coordinates once and count support types for each b.

    Equality of supports matches construct_G(): actual block shape and exact
    local nonzero coordinates. All occupied blocks are considered, including
    both triangles and partial edge blocks. No dense bitmaps are allocated.
    """
    def __init__(self, A, threshold=SMALL_THRESHOLD,
                 small_divisor=SMALL_DIVISOR, large_divisor=LARGE_DIVISOR,
                 absolute_cap=None):
        if min(threshold, small_divisor, large_divisor) < 1:
            raise ValueError('threshold and divisors must be positive')
        if absolute_cap is not None and absolute_cap < 2:
            raise ValueError('absolute cap must be >= 2')
        A = coo_matrix(A, copy=True)
        A.sum_duplicates()
        A.eliminate_zeros()
        self.shape = A.shape
        if self.shape[0] != self.shape[1]:
            raise ValueError('This initial screening criterion assumes a square matrix')
        self.n = self.shape[0]
        self.rows = A.row.astype(np.int64, copy=False)
        self.cols = A.col.astype(np.int64, copy=False)
        self.nnz = len(self.rows)
        self.h = int(np.max(np.abs(self.rows - self.cols))) if self.nnz else 0
        self.threshold = threshold
        self.divisor = small_divisor if self.n <= threshold else large_divisor
        self.dimension_limit = self.n // self.divisor
        self.b_max = min(self.h, self.dimension_limit)
        if absolute_cap is not None:
            self.b_max = min(self.b_max, absolute_cap)

    def candidate_sizes(self):
        return range(2, self.b_max + 1)

    def count_supports(self, b):
        """Return K_s(b) and occupied count without building Block/Event objects.

        Use sorted local row-major indices x*b+y as a sparse bitmap signature.
        The nominal stride b is fixed for this call; including the actual
        shape makes this equivalent to a tuple of local coordinate pairs.
        """
        if not isinstance(b, (int, np.integer)) or isinstance(b, bool) or b < 1:
            raise ValueError('b must be a positive integer')
        start = perf_counter()
        if not self.nnz:
            return SupportCount(b, 0, 0, perf_counter()-start)
        bi, x = np.divmod(self.rows, b)
        bj, y = np.divmod(self.cols, b)
        local = x*b + y
        # Sort by block row, block column, then local position.
        order = np.lexsort((local, bj, bi))
        bi, bj, local = bi[order], bj[order], local[order]
        cuts = np.flatnonzero((bi[1:] != bi[:-1]) | (bj[1:] != bj[:-1])) + 1
        bounds = np.concatenate(([0], cuts, [self.nnz]))
        signatures = set()
        for lo, hi in zip(bounds[:-1], bounds[1:]):
            height = min(b, self.n - int(bi[lo])*b)
            width = min(b, self.n - int(bj[lo])*b)
            # Bytes compare exactly, not by an approximate bitmap hash.
            signatures.add((height, width, local[lo:hi].tobytes()))
        return SupportCount(b, len(bounds)-1, len(signatures), perf_counter()-start)

    @staticmethod
    def select_two(candidates):
        """Use smaller b to break ties; compare ratios exactly as fractions."""
        if not candidates:
            return None, None
        b1 = min(candidates, key=lambda x: (x.distinct_supports, x.b)).b
        remaining = [x for x in candidates if x.b != b1]
        b2 = min(remaining, key=lambda x: (Fraction(x.distinct_supports, x.b), x.b)).b if remaining else None
        return b1, b2

    def run(self, on_candidate=None):
        start = perf_counter()
        candidates = []
        for b in self.candidate_sizes():
            record = self.count_supports(b)
            candidates.append(record)
            if on_candidate is not None:
                on_candidate(record)
        b1, b2 = self.select_two(candidates)
        return BlockSelection(self.shape, self.nnz, self.h, self.dimension_limit,
                              self.b_max, candidates, b1, b2, perf_counter()-start)


def export_csv(path, matrix_name, screen, result):
    """One row per tested size, with selection and screening metadata."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = ['matrix', 'n', 'scalar_nonzeros', 'half_bandwidth', 'threshold',
              'dimension_divisor', 'dimension_limit', 'b_max', 'block_size',
              'occupied_blocks', 'distinct_supports', 'supports_per_b',
              'support_redundancy', 'support_redundancy_pct', 'selected_criterion', 'seconds']
    with path.open('w', newline='', encoding='utf-8') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for record in result.candidates:
            label = 'min_supports' if record.b == result.b1 else ('min_supports_per_b' if record.b == result.b2 else '')
            writer.writerow(dict(matrix=matrix_name, n=screen.n,
                scalar_nonzeros=result.nnz, half_bandwidth=result.half_bandwidth,
                threshold=screen.threshold, dimension_divisor=screen.divisor,
                dimension_limit=result.dimension_limit, b_max=result.b_max,
                block_size=record.b, occupied_blocks=record.occupied_blocks,
                distinct_supports=record.distinct_supports,
                supports_per_b=record.supports_per_b,
                support_redundancy=record.support_redundancy,
                support_redundancy_pct=(100*record.support_redundancy
                    if record.support_redundancy is not None else None),
                selected_criterion=label,
                seconds=record.seconds))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('matrix', type=Path, help='Matrix name or path (.mtx, .mat, .mtx.gz)')
    parser.add_argument('--matlab', help='Path to MATLAB executable if not on PATH')
    parser.add_argument('--no-download', action='store_true', help='Use local files only')
    parser.add_argument('--threshold', type=int, default=SMALL_THRESHOLD)
    parser.add_argument('--small-divisor', type=int, default=SMALL_DIVISOR)
    parser.add_argument('--large-divisor', type=int, default=LARGE_DIVISOR)
    parser.add_argument('--cap', type=int, default=None, help='Optional extra upper bound; off by default')
    parser.add_argument('--output', type=Path, help='Output CSV path (default results/block_screening/<matrix>.csv)')
    args = parser.parse_args()
    try:
        A, source = get_matrix(args.matrix, matlab=args.matlab, allow_download=not args.no_download)
        name = canonical_name(matrix_name_and_format(source)[0])
        screen = BlockSizeScreen(A, args.threshold, args.small_divisor, args.large_divisor, args.cap)
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f'Error: {exc}\n')
    print(f'{name}: n={screen.n}, scalar nonzeros={screen.nnz}, half-bandwidth h={screen.h}', flush=True)
    print(f'Dimension cap: n/{screen.divisor} -> {screen.dimension_limit}; b_max={screen.b_max}; candidates={len(screen.candidate_sizes())}', flush=True)
    if args.cap is not None:
        print(f'Extra user-specified cap: {args.cap}', flush=True)
    if len(screen.candidate_sizes()) > 1000:
        print('Warning: large candidate set; every integer size will be tested.', flush=True)
    print('    b | occupied blocks | distinct supports |      K_s/b |     Q(b) % | seconds', flush=True)
    def report(r):
        q = f'{100*r.support_redundancy:.4f}' if r.support_redundancy is not None else 'N/A'
        print(f'{r.b:5d} | {r.occupied_blocks:15d} | {r.distinct_supports:17d} | {r.supports_per_b:10.4f} | {q:>10} | {r.seconds:8.3f}', flush=True)
    result = screen.run(report)
    print('Previous automatic criteria (reference only; choose block sizes manually):')
    for label, b in [('b1 (min K_s)', result.b1), ('b2 (min K_s/b, excluding b1)', result.b2)]:
        if b is None:
            print(f'{label}: unavailable (not enough candidates within the bound)')
        else:
            r = next(r for r in result.candidates if r.b == b)
            print(f'{label}: {b}; K_s={r.distinct_supports}; K_s/b={r.supports_per_b:.6g}')
    print(f'Screening time: {result.seconds:.3f} s')
    output = args.output or Path('results/block_screening') / f'{name}.csv'
    export_csv(output, name, screen, result)
    print(f'CSV: {output}')


if __name__ == '__main__':
    main()
