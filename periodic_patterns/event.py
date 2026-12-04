"""One event type and its global occurrence set G_alpha."""
from dataclasses import dataclass, field

@dataclass
class Event:
    alpha: int
    shape: tuple[int, int]
    bitmap: tuple[tuple[int, int], ...]
    G: set[tuple[int, int]] = field(default_factory=set)

    @property
    def size(self):
        return len(self.G)
