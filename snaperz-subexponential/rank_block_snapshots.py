"""Replay inverse ticks from the two lists of sampled mass differences."""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from itertools import pairwise


@dataclass(frozen=True)
class Snapshot:
    gap: int
    # Signed mass differences relative to a single reference cut. Each list
    # follows consecutive cyclic cuts, from left to right, ending/starting
    # at the corresponding strip boundary.
    left: tuple[int, ...]
    right: tuple[int, ...]


def outside_piles(n: int, start: int, masses: tuple[int, ...]) -> tuple[int, ...]:
    """Recover consecutive pile sizes, using the full mass at the seam."""
    return tuple(
        b - a + n * ((start + i + 1) % n == 0)
        for i, (a, b) in enumerate(pairwise(masses))
    )


def interior(n: int, first: int, row: tuple[int, ...]) -> tuple[int, ...]:
    """Advance the interior only. No particle can cross the physical seam."""
    values = []
    for j in range(1, len(row) - 1):
        site = (first + j) % n
        left = row[j - 1] if site else 0
        right = row[j + 1] if site + 1 < n else 0
        here = row[j]
        if here:
            values.append((left == 0) + here * (right > 0))
        else:
            values.append(max(0, left - 1))
    return tuple(values)


def replay(
    n: int, start: int, initial: tuple[int, ...], snapshots: Iterable[Snapshot]
) -> Iterator[tuple[int, ...]]:
    """Yield the strip row after every tick, including the final update."""
    if not 0 <= start < n or not 1 <= len(initial) <= n:
        raise ValueError("invalid strip")
    end = start + len(initial)
    strip = initial
    for sample in snapshots:
        d = sample.gap
        if d < 1 or min(len(sample.left), len(sample.right)) <= d:
            raise ValueError("insufficient boundary data")
        left = outside_piles(n, start - d, sample.left[-(d + 1) :])
        right = outside_piles(n, end, sample.right[: d + 1])
        row = left + strip + right
        for margin in range(d, 0, -1):
            row = interior(n, start - margin, row)
            strip = row[margin - 1 : margin - 1 + len(initial)]
            yield strip
