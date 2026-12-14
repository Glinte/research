"""Measure how many short peaks use the rarest of three possible outcomes."""

from collections import Counter, defaultdict

from pruned_forest import positions, peaks
from rank_peak_bits import cuts


def outcomes(paths, i):
    """Report the completed short peaks of rank i+1, omitting the return."""
    n = len(paths)
    x, y, z = (paths[r] for r in range(i, i+3))
    for s, e in peaks(y):
        if 2 <= e-s <= n and e < len(y)-1:
            if x[s+1] == y[s+1]:
                kind = 'J'
            elif max(z[s:e-1]) > y[s]:
                kind = 'split'
            else:
                kind = 'hidden'
            yield s, e, kind


def census(paths, radius):
    """Return totals for each outcome, used keys, three-outcome keys and edits."""
    totals = Counter()
    keys = mixed = edits = 0
    for j in cuts(len(paths)):
        i = j+1
        groups = defaultdict(Counter)
        y = paths[i+1]
        for s, e, kind in outcomes(paths, i):
            past = y[max(0, s-radius):s].tobytes()
            groups[y[s], e-s-1, past][kind] += 1
            totals[kind] += 1
        keys += len(groups)
        for group in groups.values():
            if len(group) == 3:
                mixed += 1
                edits += min(group.values())
    return totals['J'], totals['split'], totals['hidden'], keys, mixed, edits


if __name__ == "__main__":
    import sys

    for n in map(int, sys.argv[1:]):
        paths = positions(n)
        for radius in (0, n, 4*n):
            print(n, radius, *census(paths, radius), flush=True)
