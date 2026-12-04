"""Step 1: construct the occupied blocks and G_alpha, without scanning empty blocks."""
from dataclasses import dataclass
from collections import defaultdict
from numbers import Integral
from scipy.sparse import coo_matrix
from .block import Block
from .event import Event

@dataclass
class MatrixAnalysis:
    matrix_shape: tuple[int, int]
    b: int
    grid_shape: tuple[int, int]
    blocks: dict[tuple[int, int], Block]
    events: dict[int, Event]

    @property
    def G(self):
        return {alpha: event.G for alpha, event in self.events.items()}


def construct_G(A, b: int) -> MatrixAnalysis:
    """Group by shape and support only, not numerical coefficient equality.

    Event IDs are assigned in lexicographic block-coordinate order, starting at 1.
    Sparse duplicates are summed and explicit zeros removed before grouping.
    """
    if isinstance(b, bool) or not isinstance(b, Integral) or b < 1:
        raise ValueError('b must be a positive integer')
    A = coo_matrix(A, copy=True)
    A.sum_duplicates()
    A.eliminate_zeros()
    m, n = A.shape
    M, N = (m+b-1)//b, (n+b-1)//b
    # Accumulate nonzeros by block, keeping local coordinates.
    local = defaultdict(list)
    for u, v in zip(A.row, A.col):
        i, x = divmod(int(u), b)
        j, y = divmod(int(v), b)
        local[i+1, j+1].append((x+1, y+1))

    blocks, events, signature_to_alpha = {}, {}, {}
    for (i, j), entries in sorted(local.items()):
        shape = (min(b, m-(i-1)*b), min(b, n-(j-1)*b))
        bitmap = tuple(sorted(entries))
        signature = (shape, bitmap)
        if signature not in signature_to_alpha:
            alpha = len(events)+1
            signature_to_alpha[signature] = alpha
            events[alpha] = Event(alpha, shape, bitmap)
        alpha = signature_to_alpha[signature]
        block = Block((i,j), shape, bitmap, alpha)
        blocks[block.position] = block
        events[alpha].G.add(block.position)
    return MatrixAnalysis((m,n), b, (M,N), blocks, events)
