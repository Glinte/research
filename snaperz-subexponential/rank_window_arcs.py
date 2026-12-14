"""Minimum orbit arcs covering the first-component rows on a time grid."""

import argparse
from bisect import bisect_right

from rank_cover import contacts, step


def grid(rows, sizes):
    """Sample the last row of the first component on each adjacent pair."""
    words = {k: set() for k in sizes}
    block = dict.fromkeys(words, 0)
    prior = dict.fromkeys(words, 0)
    for t, row in enumerate(rows, 1):
        mask = contacts(row)
        for k, marks in words.items():
            block[k] |= mask
            if t % k:
                continue
            if t > k:
                both = block[k] | prior[k]
                width = ((both+2) & ~both).bit_length()-1
                if width > 1:
                    marks.add(row[:width])
            prior[k], block[k] = block[k], 0
    return words


def paths(marks, diameter):
    """Coordinates of marked runs separated by gaps larger than the diameter."""
    edge = {}
    starts = set(marks)
    for x in marks:
        row = x
        for distance in range(1, diameter+1):
            row = step(row)
            if row in marks:
                edge[x] = row, distance
                starts.discard(row)
                break
    unseen = set(marks)
    while unseen:
        x = starts.pop() if starts else next(iter(unseen))
        distances = []
        offset = 0
        while x in unseen:
            unseen.remove(x)
            distances.append(offset)
            if x not in edge:
                yield distances, None
                break
            x, d = edge[x]
            offset += d
        else:
            yield distances, offset


def minimum(points, diameter, period=None):
    """Minimum equal-length closed intervals covering sorted line or circle points."""
    n = len(points)
    if not n:
        return 0
    if period is None:
        count = i = 0
        while i < n:
            count += 1
            i = bisect_right(points, points[i]+diameter, i+1)
        return count
    # Try every start on the circle. Jump over powers of two greedy arcs.
    doubled = points + [x+period for x in points]
    powers = [[bisect_right(doubled, x+diameter) for x in doubled]+[2*n]]
    while 1 << len(powers) < n:
        prev = powers[-1]
        powers.append([prev[t] for t in prev])
    best = n
    for start in range(n):
        pos, count = start, 1
        for j in reversed(range(len(powers))):
            i = powers[j][pos]
            if i < start+n:
                pos = i
                count += 1 << j
        best = min(best, count)
    return best


def cover(marks, radius):
    """Minimize the number of arbitrary centers within radius steps either way."""
    diameter = 2*radius
    return sum(minimum(points, diameter, cycle)
               for points, cycle in paths(marks, diameter))


def packed(n):
    x = (0,)*n
    while True:
        x = step(x)
        yield x
        if not x[-1]:
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", type=int)
    parser.add_argument("sizes", type=int, nargs="+")
    args = parser.parse_args()
    if args.width < 2 or min(args.sizes) < 1:
        parser.error("use width at least two and positive block sizes")
    print("n block sampled_rows centers")
    for k, rows in grid(packed(args.width), args.sizes).items():
        print(args.width, k, len(rows), cover(rows, k), flush=True)
