"""An occupied block; shape and bitmap determine its support type."""
from dataclasses import dataclass

@dataclass(frozen=True)
class Block:
    position: tuple[int, int]  # 1-based block coordinates (i,j)
    shape: tuple[int, int]    # boundary blocks are not padded
    bitmap: tuple[tuple[int, int], ...]  # sorted 1-based local nonzero coordinates
    type: int  # event identifier alpha

    @property
    def signature(self):
        return self.shape, self.bitmap
