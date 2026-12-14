"""Check physical exchanges on the selected-gap clock of an even packed lap."""

from collections import defaultdict
from itertools import pairwise, product
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from snaperz import sweep


class Record(NamedTuple):
    start: int
    end: int
    reverse_start: int
    reverse_end: int
    silent: bool
    carry: bool


def lap(n):
    root = (n,)+(0,)*(n-1)
    rows = [root]
    while (x := inverse_sweep(rows[-1])) != root:
        rows.append(x)
    return rows+[root]


def episodes(rows, j):
    marks, result = [], []
    for t, (x, y) in enumerate(pairwise(rows)):
        if x[j] and not rows[t-1][j]:
            g = t
            a = 0
        if x[j]:
            a += int(not x[j-1])
            if not y[j]:
                if a:
                    marks.append(len(result))
                result.append((g, t, a, rows[g][j]))
    return result, marks


def decode(bits, mirror):
    """Use only the two readings of one collision bit between matched zeros."""
    i = 0
    for hit in bits:
        if hit:
            yield -1
        else:
            assert not mirror[i]
            i += 1
            start = i
            while i < len(mirror) and mirror[i]:
                i += 1
            yield i-start
    assert i == len(mirror)


def records(rows, j):
    events, selected = episodes(rows, j)
    n, period = len(rows[0]), len(rows)-1
    for k, (l, r) in enumerate(pairwise(selected)):
        start, end = events[l][1]+1, events[r][1]+1
        m = sum(rows[start][:j])
        first = events[selected[-1-k]][0]-1
        last = events[selected[-2-k]][0]-1
        assert first == (m-n-start) % period
        assert last == (sum(rows[end][:j])-n-end) % period
        silent = (l+1 < r and all(g == e and h == 1 for g, e, _, h in events[l+1:r]))
        carry = l+1 == r and rows[start][j+1] > 0
        rec = Record(start, end, last, first, silent, carry)
        assert not (silent and carry)
        key = []
        for g, e, a, h in events[l+1:r+1]:
            if e > g or h > 1:
                key.append((g-start, e-start, a, h))
        for edge in (j, j+1):
            bits = [x[edge-1] and x[edge] for x in rows[start:end]]
            mirror = [x[edge-1] and x[edge] for x in rows[first:last:-1]]
            flow = list(decode(bits, mirror))
            for flux, x in zip(flow, rows[start:end], strict=True):
                assert flux == (-1 if x[edge] and x[edge-1] else max(0, x[edge-1]-1))
            if edge == j:
                for g, e, a, h in events[l+1:r+1]:
                    assert flow[g-1-start] == h
            else:
                # Nonzero outgoing flux or the tick after a negative flux
                # distinguishes every visible tick, including the final drop.
                visible = {t for g, e, _, _ in key for t in range(g, e+1)}
                assert visible == {t for t, f in enumerate(flow)
                                   if f or (t and flow[t-1] < 0)}
                for g, e, a, h in key:
                    if not a:
                        assert h == 1+flow[e]
                    else:
                        u, v, wait, _ = events[selected[-2-k]]
                        assert h == v-u+1-wait
        yield (m, end-start, tuple(key)), rec


def exchange(x, y, j):
    left, right = x[:j], y[j+1:]
    pile = len(x)-sum(left)-sum(right)
    assert (pile > 0) == (x[j] > 0) and pile >= 0
    return left+(pile,)+right


def reflect(x, p):
    for _ in range(p-1):
        x = sweep(x)
    return retiming_word(x)


def check(rows, j, a, b):
    legal = not (a.silent and b.carry)
    for i, l, k, r in ((a.start, a.end, b.start, b.end),
                       (a.reverse_start, a.reverse_end, b.reverse_start, b.reverse_end)):
        assert l-i == r-k
        path = [exchange(rows[i+t], rows[k+t], j) for t in range(l-i+1)]
        assert all(inverse_sweep(x) == y for x, y in pairwise(path)) == legal
    for i, k, u, v in ((a.start, b.start, a.reverse_end, b.reverse_end),
                       (a.end, b.end, a.reverse_start, b.reverse_start)):
        x = exchange(rows[i], rows[k], j)
        assert reflect(x, sum(x[:j])) == exchange(rows[u], rows[v], j)
    return int(not legal)


def inspect(rows, j, exhaustive):
    groups = defaultdict(list)
    count = rejected = 0
    for key, record in records(rows, j):
        groups[key].append(record)
    for key, group in groups.items():
        if not exhaustive:
            cases = {(r.silent, r.carry): r for r in group}
            if (True, False) not in cases or (False, True) not in cases:
                continue
            group = list(cases.values())
            print("key", key, "examples", group)
        for a, b in product(group, repeat=2):
            rejected += check(rows, j, a, b)
            count += 1
    return count, rejected


if __name__ == "__main__":
    total = excluded = 0
    for n in range(4, 21, 2):
        rows = lap(n)
        for j in range(1, n-1):
            pairs, bad = inspect(rows, j, True)
            total += pairs
            excluded += bad
    print("short laps", total, "pairs", excluded, "forbidden")
    total, excluded = inspect(lap(38), 26, False)
    assert excluded
    print("width 38", total, "pairs", excluded, "forbidden")
