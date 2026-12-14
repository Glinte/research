"""Check both contracted clocks and close shifts with only a bare wait list."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

sparse = run_path(str(Path(__file__).with_name("rank-flux-erasure.py")))
tokens = sparse["tokens"]


class Entry(NamedTuple):
    r: int
    b: int
    a: int
    q: bool
    n: int = 0


def reduce(data):
    ids = [i for i, x in enumerate(data) if x.q or not x.a]
    kept = []
    for t, i in enumerate(ids):
        steps = (i-ids[t-1]) % len(data) or len(data)
        extra = sum(data[i-s].r+1 for s in range(1, steps))
        kept.append(data[i]._replace(r=data[i].r+extra, n=steps-1))
    return kept


def check_clock(data, c):
    """C gives its marks on all Q ends after contracting each Q to one tick."""
    ids = [i for i, x in enumerate(data) if x.q]
    starts = [i for i, x in enumerate(c) if x.r > 1]
    assert len(ids) == len(starts)
    n = len(data)
    for i, x in enumerate(data):
        assert x.r > x.a
        assert x.r-data[-i % n].r == x.a-data[i-1].a
        assert x.a == data[-1-i].a
        assert not x.a or x.q == data[-1-i].q
    if not ids:
        return
    lengths = [x.r+1-x.a*x.q for x in data]
    assert lengths == [x.r+1-x.a*y.q for x, y in zip(data, reversed(data), strict=True)]
    phase = [False]*n
    for t, (i, start) in enumerate(zip(ids, starts, strict=True)):
        stop = starts[t+1] if t+1 < len(starts) else len(c)
        u = c[start].a > 0
        phase[i] = u
        duration = 1-u+sum(x.b+1 for x in c[start:stop])
        distance = c[start].r-2+u
        count = (i-ids[t-1]) % n or n
        assert distance+1 == sum(lengths[i-j] for j in range(count))
        g = sum(data[i-j].r for j in range(count))+count-1
        assert g-distance == data[i].a
        elapsed = sum(data[i-j].r+data[i-j].b for j in range(count))
        assert elapsed == distance+duration == g+data[i].b
    for i, x in enumerate(data):
        assert (x.q if x.a else phase[(i+1) % n]) == data[-1-i].q


def doubled(word, k):
    codes = {}
    return [codes.setdefault(pair, len(codes)) for pair in zip(word, word[k:])]


def changes(rows, k, previous, result):
    """For each symbol keep the two most recent distinct payloads."""
    for i in rows:
        key, value = previous[i]
        last, other = result.get(key, ((i, value), None))
        if last[1] != value:
            other = last[0]
        result[key] = (i, value), other
        if other is not None and abs(i-other) < k:
            yield i


def shifted(context, fields, k):
    data = list(zip(context, fields, strict=True))
    out = set(changes(range(len(data)), k, data, {}))
    out.update(changes(reversed(range(len(data))), k, data, {}))
    return out


def count(data, scales, stats):
    n = len(data)
    k = 1
    s = [(x.r, x.a > 0, x.n) for x in data]
    a = [x.a for x in data]
    q = [x.q for x in data]
    while (2*scales[0]+1)*k <= n:
        for scale in scales:
            margin = scale*k
            if 2*margin+k > n:
                break
            context = [tuple(s[i-margin:i+margin+1:k])
                       for i in range(margin, len(s)-margin)]
            end = len(s)-margin
            selected = shifted(context, a[margin:end], k) & shifted(
                context, q[margin:end], k)
            if not selected:
                # Longer contexts can only lose shifts.
                break
            stats[scale] += len(selected)
            stats["longest"] = max(stats["longest"], k)
        s, a, q = (doubled(word, k) for word in (s, a, q))
        k *= 2


def check(n, scales):
    rows = sparse["lap"](n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    previous = None
    for j in range(1, n+1):
        data = []
        if j != n:
            raw, _, actual = tokens["receive"](*columns[j-1:j+2])
            data = [Entry(x.gap, x.b, a, x.q) for x, (a, _) in zip(raw, actual, strict=True)]
        if previous is not None:
            check_clock(previous, data)
            kept = reduce(previous)
            check_clock(kept, data)
            count(kept, scales, stats)
            stats["retained"] += len(kept)
        previous = data
    return n, stats["retained"], *(stats[scale] for scale in scales), stats["longest"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    scales = [0, 1, 2, 4]
    print("n retained", *scales, "longest")
    for n in args.widths or range(2, 37):
        print(*check(n, scales), flush=True)
