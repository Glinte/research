"""Read even packed laps as one Dyck forest plus intervening rank excursions.

The census takes a literal lap. The counting bound in pruned-forest.md does
not require this encoder or the table of local choices as input.
"""

from array import array
from collections import Counter, defaultdict
from itertools import groupby
from typing import NamedTuple

from snaperz import sweep


def packed(n):
    """Zero-based positions per one-based rank. Include the final packed row."""
    if n < 2 or n % 2:
        raise ValueError("positive even width required")
    return positions(n)


def positions(n):
    """Literal forward lap for either parity, including both packed endpoints."""
    if n < 1:
        raise ValueError("positive width required")
    paths = {i: array("I", [0]) for i in range(1, n+1)}
    x = (n,)+(0,)*(n-1)
    while True:
        x = sweep(x)
        i = 1
        for j, k in enumerate(x):
            for _ in range(k):
                paths[i].append(j)
                i += 1
        if x[0] == n:
            return paths


def lower(path):
    """The preceding odd rank, or the even rank before inserting excursions."""
    return array("I", [0]) + array("I", map(min, path, path[1:]))


def peaks(path):
    """Maximal constant intervals [s,e) entered by D and left by U."""
    start = None
    for t in range(1, len(path)):
        if path[t] > path[t-1]:
            start = t
        elif path[t] < path[t-1]:
            if start is not None:
                yield start, t
            start = None


def motion(path):
    letters = {1: "D", -1: "U"}
    return "".join(letters[b-a] for a, b in zip(path, path[1:]))


def walk(h, word):
    path = array("I", [h])
    for c in word:
        path.append(path[-1]+{"D": 1, "U": -1}[c])
    if path[-1] != h or max(path) != h:
        raise ValueError("expected a balanced forest")
    return path


def encode(paths):
    """Return the last particle's forest and the nonempty peak corrections."""
    n = len(paths)
    word = motion(paths[n])
    top = word[1-n:]+word[:1-n]
    insertions = {}
    for m in range(2, n, 2):
        x, y = paths[m], paths[m+1]
        for s, e in peaks(y):
            if x[s+1] < x[s]:
                insertions[m, s] = motion(x[s:e+1])
    return top, insertions


def decode(n, top, insertions):
    """Reconstruct every particle position, starting at the packed phase."""
    if n < 2 or n % 2:
        raise ValueError("positive even width required")
    z = walk(n-1, top)
    if z[n-1] != 0:
        raise ValueError("expected the packed ramp")
    paths = {n: z[n-1:]+z[1:n]}
    pending = dict(insertions)
    for m in range(n-2, 0, -2):
        y = paths[m+1] = lower(paths[m+2])
        x = paths[m] = lower(y)
        for s, e in peaks(y):
            if (m, s) in pending:
                word = pending.pop((m, s))
                if len(word) != e-s:
                    raise ValueError("incorrect excursion duration")
                x[s:e+1] = walk(x[s], word)
    if pending:
        raise ValueError("excursion outside a peak")
    paths[1] = lower(paths[2])
    return paths


class Census(NamedTuple):
    period: int
    inserted: int
    distinct: int
    long: int
    disagreements: int
    top_types: int
    top_runs: int
    types: int
    runs: int


def intern(word, types):
    """Share equal ordered subtrees across all input words, ignoring depth."""
    stack = [[]]
    for c in word:
        if c == "U":
            stack.append([])
        else:
            children = tuple(stack.pop())
            stack[-1].append(types.setdefault(children, len(types)))
    if len(stack) != 1:
        raise ValueError("unbalanced forest")
    return tuple(stack[0])


def runs(word):
    return sum(1 for _ in groupby(word))


def census(paths, limit, radius):
    """Use a most frequent insertion for every short peak context.

    Left and right contexts stop at the packed endpoints. The offset of
    the peak in the window is explicit. Long peaks default to no insertion.
    """
    if limit < 0 or radius < 0:
        raise ValueError("nonnegative limit and radius required")
    word = motion(paths[len(paths)])
    types = {}
    roots = intern(word[1-len(paths):]+word[:1-len(paths)], types)
    top_types = len(types)
    top_runs = runs(roots)+sum(map(runs, types))
    words = set()
    inserted = long = disagreements = 0
    for m in range(2, len(paths), 2):
        x, y, z = (paths[i] for i in range(m, m+3))
        groups = defaultdict(Counter)
        for s, e in peaks(y):
            word = ""
            if x[s+1] < x[s]:
                word = motion(x[s:e+1])
                inserted += 1
                if e-s > limit and word not in words:
                    intern(word, types)
                words.add(word)
            if e-s > limit:
                long += bool(word)
            else:
                left = max(0, s-radius)
                key = y[s], e-s, s-left, z[left:e+1+radius].tobytes()
                groups[key][word] += 1
        disagreements += sum(sum(c.values())-max(c.values()) for c in groups.values())
    return Census(len(paths[1])-1, inserted, len(words), long, disagreements,
                  top_types, top_runs, len(types), runs(roots)+sum(map(runs, types)))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--radius", type=int, default=0)
    args = parser.parse_args()
    print("n", *Census._fields)
    for width in args.width:
        bound = width if args.limit is None else args.limit
        print(width, *census(packed(width), bound, args.radius), flush=True)
