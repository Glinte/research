"""Measure how much of a lower rank is determined from either end of a peak.

This takes a literal lap. The counting theorem in rank-fringes.md uses
factor bounds and does not construct any of the prediction tables here.
"""

from array import array
from collections import defaultdict
from typing import NamedTuple

from pruned_forest import lower, peaks, positions, runs


def moves(x):
    return "".join("S" if a == b else "U" if a > b else "D"
                   for a, b in zip(x, x[1:]))


def encode(paths):
    """Top motion and all nonconstant corrections, indexed by rank and start."""
    data = {}
    for i in range(1, len(paths)):
        x = paths[i]
        for s, e in peaks(paths[i+1]):
            if x[s+1] < x[s]:
                data[i, s] = moves(x[s:e+1])
    return moves(paths[len(paths)]), data


def decode(n, top, data):
    """Recover a lap promised to be in this format."""
    if n < 1:
        raise ValueError("positive width required")
    x = [0]
    for c in top:
        x.append(x[-1]+{"D": 1, "U": -1, "S": 0}[c])
    paths = {n: x}
    pending = dict(data)
    for i in reversed(range(1, n)):
        y = paths[i+1]
        x = paths[i] = lower(y)
        for s, e in peaks(y):
            word = pending.pop((i, s), None)
            if word is None:
                continue
            if len(word) != e-s:
                raise ValueError("incorrect correction length")
            for t, c in enumerate(word, s+1):
                x[t] = x[t-1]+{"D": 1, "U": -1, "S": 0}[c]
                if t < e and x[t] >= x[s]:
                    raise ValueError("not a primitive excursion")
            if x[e] != x[s]:
                raise ValueError("incorrect correction endpoint")
    if pending:
        raise ValueError("unused corrections")
    return paths


def plateaus(y):
    """Include nonpeaks, since a window can see just one end."""
    s = 0
    for t in range(1, len(y)):
        if y[t] != y[s]:
            if t > s+1:
                yield s, t
            s = t
    if len(y) > s+1:
        yield s, len(y)


def contexts(y, z, radius):
    """Each plateau's interior times and their two exact context identifiers."""
    if radius < 1:
        raise ValueError("positive radius required")
    # Start with the padded word at an endpoint. Grow only one letter
    # per step towards the other end, even in a very long plateau.
    starts = {}
    trie = {}
    width = max(max(y), max(z))+1
    letters = array("Q", [0])*radius
    letters.extend(1+a*width+b for a, b in zip(y, z))
    letters.extend([0]*(radius+1))

    def side(origin, end, step):
        context = letters[origin:origin+2*radius+1].tobytes()
        handle = -1-starts.setdefault((step, context), len(starts))
        for t in range(origin+step, end, step):
            outside = t+2*radius if step == 1 else t
            handle = trie.setdefault((handle, letters[outside]), len(trie))
            yield t, handle

    for s, e in plateaus(y):
        yield s, e, [*side(s, e, 1), *side(e, s, -1)]


def exceptions(x, y, z, radius):
    """At most twice the minimum number of plateaus to omit at this rank."""
    live = defaultdict(list)
    removed = set()
    for s, _, records in contexts(y, z, radius):
        for t, key in records:
            stack = live[key]
            while stack and stack[-1][0] in removed:
                stack.pop()
            if stack and stack[-1][1] != x[t]:
                removed.update((s, stack[-1][0]))
                break
        else:
            for t, key in records:
                live[key].append((s, x[t]))
    return removed


def forest(word, table):
    """One leaf symbol for a stay, one rule per distinct ordered subtree."""
    stack = [[]]
    for c in word:
        if c == "U":
            stack.append([])
        elif c == "S":
            stack[-1].append(0)
        else:
            children = tuple(stack.pop())
            stack[-1].append(table.setdefault(children, len(table)+1))
    roots, = stack
    return roots


class Census(NamedTuple):
    period: int
    corrections: int
    long: int
    distinct_long: int
    exceptions: int
    top_types: int
    types: int
    list_runs: int


def census(paths, radius):
    if radius < 1:
        raise ValueError("positive radius required")
    n = len(paths)
    top, data = encode(paths)
    table = {}
    # Start at the maximum so U opens in both the top word and corrections.
    roots = forest(top[1-n:]+top[:1-n], table)
    top_types = len(table)
    long = [w for w in data.values() if len(w) > radius]
    distinct = set(long)
    for word in distinct:
        forest(word, table)
    count = sum(len(exceptions(paths[i], paths[i+1], paths[min(n, i+2)], radius))
                for i in range(1, n))
    return Census(len(top), len(data), len(long), len(distinct), count,
                  top_types, len(table), runs(roots)+sum(map(runs, table)))


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    parser.add_argument("--radius", type=int)
    args = parser.parse_args()
    print("n", *Census._fields)
    for n in args.width:
        print(n, *census(positions(n), n if args.radius is None else args.radius),
              flush=True)
