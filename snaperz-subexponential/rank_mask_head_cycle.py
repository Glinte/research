"""Periodic Catalan examples with a single sixteen-zero visit of long duration."""

from typing import NamedTuple


class Cluster(NamedTuple):
    """Equally high peaks spaced by twice stride about a common time."""

    center: int
    height: int
    count: int = 1
    stride: int = 1

    def first(self):
        return self.center - self.stride * (self.count - 1)

    def next_peak(self, p, tick):
        """Return ordinary ticks until this cluster's next peak and its height."""
        start = (self.first() + self.height - p) // 2
        elapsed = (tick - start) % p
        index = (elapsed + self.stride - 1) // self.stride
        wait = (index * self.stride if index < self.count else p) - elapsed
        return wait, self.height


def clock_peaks(p):
    """One tuple of peak clusters per walk up to the first constant-height wall."""
    if p < 9 or p % 3:
        raise ValueError("period must be a multiple of three at least nine")

    head = Cluster(0, p)
    yield (head,)
    yield head, Cluster(p, 2 * p - 2)
    three = Cluster(p, 2 * p - 2, 3)
    yield (three,)

    # The first enlargement from three to six needs two extra lifts.
    center = Cluster(0, 3 * p - 6)
    yield three, center
    pair = Cluster(0, 3 * p - 5, 2, 3)
    yield center, pair
    opposite = (Cluster(0, 3 * p - 4), Cluster(p, 4 * p - 10))
    yield pair, *opposite
    yield *opposite, Cluster(p, 4 * p - 9, 2, 3)

    for k in range(2, p // 3 + 1):
        origin = p if k % 2 == 0 else 0
        h = (k + 2) * p - k * k - 5
        block = Cluster(origin, h, 3 * k)
        yield (block,)
        if 3 * k == p:
            return

        high = h + p - 3 * k - 1
        fresh = (Cluster(p - origin, high),)
        yield block, *fresh
        for a in range(1, k + 1):
            retained = fresh
            fresh = (Cluster(p - origin, high + a, a + 1, 3),)
            if a < k:
                fresh += (Cluster(origin, h + 2 + a, k - a, 3),)
            yield retained + fresh


def clock_row(p, tick):
    """Inverse tick in the auxiliary cycle whose first pile runs from 1 to p."""
    piles = []
    previous = 0
    for clusters in clock_peaks(p):
        wait, height = min(group.next_peak(p, tick) for group in clusters)
        mass = height - wait
        piles.append(mass - previous)
        previous = mass
    return tuple(piles) + (0,) * (previous - len(piles))


def section_row(p):
    """A Catalan cycle of period p with one sixteen-zero visit, returned here."""
    if p < 468:
        raise ValueError("sixteen-zero examples require a period at least 468")
    row = clock_row(p, 16)
    width = len(row) + p - 482
    section = (p - 450,) + (0,) * 16 + (p - 17,) + row[2:]
    return section[:width] + (0,) * max(0, width - len(section))
