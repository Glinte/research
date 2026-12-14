"""Pack disjoint prefix covers after merging overlapping autonomous excursions."""

from typing import NamedTuple

from rank_release_images import Lap


class Counts(NamedTuple):
    raw: int
    distinct: int
    maximal: int
    covers: int
    largest: int
    endpoints: int


def active(lap, m):
    """Output intervals [a,b) with free exterior and full internal contact."""
    if m == lap.n:
        yield 1, len(lap.rows)+1
        return
    exterior = 1 << m
    internal = exterior-2
    start = 1
    union = 0
    for t, mask in enumerate(lap.masks, 1):
        if mask & exterior:
            if union & internal == internal:
                yield start, t
            union = 0
            start = t+1
        else:
            union |= mask


def intervals(lap, m, origins):
    """Retain the longest walks first, tracking states in accepted walks."""
    visited = set()
    for a, b in sorted(origins.values(), key=lambda ab: ab[0]-ab[1]):
        if lap.rows[a][:m] in visited:
            continue
        if m < lap.n:
            visited.update(lap.rows[t][:m] for t in range(a, b))
        yield a, b


def measure(lap, m, minimum_length=1):
    if minimum_length < 1:
        raise ValueError('need a positive minimum cover length')
    raw = 0
    origins = {}
    for a, b in active(lap, m):
        raw += 1
        origins[lap.rows[a][:m]] = a, b
    maximal = covers = largest = endpoints = 0
    needed = (1 << m)-2
    for a, b in intervals(lap, m, origins):
        maximal += 1
        union = count = 0
        first = a
        # The previous minimum last-contact time. When it increases,
        # exactly one new endpoint appears on this walk.
        minimum = a-1
        last = [minimum]*(m-1)
        for t in range(a, b):
            mask = lap.masks[t-1] & needed
            union |= mask
            if union == needed and t-first+1 >= minimum_length:
                first = t+1
                union = 0
                count += 1
            while mask:
                cut = mask.bit_length()-1
                last[cut-1] = t
                mask ^= 1 << cut
            current = min(last)
            if current > minimum:
                minimum = current
                endpoints += 1
        covers += count
        largest = max(largest, count)
    return Counts(raw, len(origins), maximal, covers, largest, endpoints)


def census(n, minimum_length=1):
    lap = Lap(n)
    table = [measure(lap, m, minimum_length) for m in range(2, n+1)]
    return len(lap.rows), [max(col) if field == 'largest' else sum(col)
                           for field, col in zip(Counts._fields, zip(*table))]


if __name__ == '__main__':
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='+')
    parser.add_argument('--minimum', type=int, default=1)
    args = parser.parse_args()

    print('n period', *Counts._fields)
    for n in args.widths:
        p, totals = census(n, args.minimum)
        print(n, p, *totals, flush=True)
