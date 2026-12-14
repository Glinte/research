"""Common rank histories on either side of one marked closing cut."""

import argparse
from collections import defaultdict
from itertools import combinations
from typing import NamedTuple

from rank_gap_forest import Forest
from rank_release_images import Lap


class Pair(NamedTuple):
    radius: int
    # Block comprises one-based ranks left+1 through right.
    left: int
    right: int
    first: int
    second: int
    # Exterior cuts, closing cut, contact site and rounded duration.
    group: tuple


def groups(forest):
    """First marks whose intervals lie in the same free rectangle."""
    for children in forest.children.values():
        hits = defaultdict(list)
        for link in children:
            mark = link.event
            t, a, h = forest.first[mark]
            k = 1 << (forest.span[mark].bit_length()-1)
            hits[a, a+mark.cut, a+len(mark.row), h, k].append(t)
        for key, times in hits.items():
            if len(times) >= 2:
                yield key, sorted(times)


def best_pair(lap, key, u, v):
    """Largest disjoint symmetric windows with two matching ranks per border.

    The windows must include both witnesses. Both internal slices lie on
    one side of the closing cut and differ at the central output.
    """
    a, c, b, _, k = key
    rows = lap.rows
    p = len(rows)
    limit = min(u-1, p-v, (v-u-1)//2)
    if limit < k-1:
        return None
    changed = [x != y for x, y in zip(rows[u % p], rows[v % p], strict=True)]
    best = None
    for start, stop in ((a, c), (c, b)):
        if stop-start < 5 or not any(changed[start+2:stop-2]):
            continue
        left = None
        candidates = []
        for j in range(start, stop-1):
            if changed[j]:
                if left is not None:
                    candidates.append(left)
                    left = None
                continue
            if changed[j+1]:
                continue
            d = 0
            while d < limit:
                z = d+1
                if any(rows[(u+e) % p][j:j+2] != rows[(v+e) % p][j:j+2]
                       for e in (-z, z)):
                    break
                d += 1
            if left is None or d > left[0]:
                left = d, j
            if candidates:
                h, i = max(candidates)
                size = min(h, d)
                if best is None or size > best.radius:
                    best = Pair(size, i, j+2, u, v, key)
    if best is None:
        return None
    exterior = (1 << a) | (1 << b)
    radius = best.radius
    for d in range(1, radius+1):
        if any(lap.masks[t-1+e] & exterior for t in (u, v) for e in (-d, d)):
            radius = d-1
            break
    if radius < k-1:
        return None
    contact = 1 << c
    for t in (u, v):
        if t > radius+1 and not any(m & contact for m in lap.masks[t-radius-2:t-1]):
            return None
    return best._replace(radius=radius)


def longest(n):
    forest = Forest(n)
    lap = Lap(n)
    return max((pair for key, times in groups(forest) for u, v in combinations(times, 2)
                if (pair := best_pair(lap, key, u, v)) is not None), default=None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    for n in parser.parse_args().width:
        print(n, longest(n), flush=True)
