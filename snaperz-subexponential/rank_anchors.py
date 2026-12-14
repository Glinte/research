"""Group fringe conflicts using periodic controls for nearby ranks.

Measure a literal packed lap. See rank-anchors.md for the implication
for counting from n alone.
"""

from typing import NamedTuple

from rank_fringes import exceptions, plateaus, positions


def blocked(x, y):
    """J indicator of Y from adjacent paths X,Y. Set the unused tick 0 to 0."""
    result = bytearray([0])
    result.extend(a == b == c for a, b, c in zip(x[1:], y, y[1:]))
    return result


def recover(anchor, row, control, mask):
    """Yield rows above an anchor, starting with the supplied initial row.

    A control is either the J indicator at the last rank of the row or
    the positions of its next higher neighbor, aligned with the anchor.
    """
    yield tuple(row)
    for t in range(1, len(anchor)):
        left = anchor[t]
        new = []
        for r, x in enumerate(row):
            if x == left+1:
                left = x-1
            elif x >= left+2:
                left = x
            else:
                if r+1 < len(row):
                    jam = x == row[r+1]
                elif mask:
                    jam = control[t]
                else:
                    jam = x == control[t-1]
                left = x if jam else x+1
            new.append(left)
        row = tuple(new)
        yield row


class Interval(NamedTuple):
    start: int
    end: int
    last: int
    mask: bool
    period: int


def controls(paths, i, b):
    """Yield the last rank j of the strip, control kind, and control word."""
    n = len(paths)
    for j in range(i+1, min(n, i+b)+1):
        yield j, True, blocked(paths[j-1], paths[j])
        if j < n:
            yield j, False, paths[j+1]


def group(interiors, words, limit):
    """Cover specified interiors in increasing order with fewest intervals."""
    if limit < 1:
        raise ValueError("positive period limit required")
    words = list(words)
    stop = 0
    for start, end in interiors:
        if end <= stop:
            continue
        best = None
        for j, mask, word in words:
            for d in range(1, min(limit, len(word)-start)+1):
                r = start+d
                while r < len(word) and word[r] == word[r-d]:
                    r += 1
                if best is None or r > best.end:
                    best = Interval(start, r, j, mask, d)
                if r == len(word):
                    break
        if best is None or best.end < end:
            raise ValueError("no periodic control covers this interior")
        yield best
        stop = best.end


def census(paths, radius, b, limit):
    """Matching endpoints and their grouped intervals, by conflicting rank."""
    if min(radius, b, limit) < 1:
        raise ValueError("positive radius, rank distance and period limit required")
    n = len(paths)
    for i in range(2, n):
        y = paths[i+1]
        bad = exceptions(paths[i], y, paths[min(n, i+2)], radius)
        if bad:
            interiors = ((s+1, e) for s, e in plateaus(y) if s in bad)
            intervals = list(group(interiors, controls(paths, i, b), limit))
            yield i, len(bad), intervals


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--radius", type=int)
    parser.add_argument("--distance", type=int, default=1)
    parser.add_argument("--limit", type=int, default=3)
    args = parser.parse_args()
    print("n rank matching_endpoints intervals")
    for n in args.width:
        r = n if args.radius is None else args.radius
        for i, size, groups in census(positions(n), r, args.distance, args.limit):
            print(n, i, size, len(groups), flush=True)
