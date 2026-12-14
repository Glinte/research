"""Measure which multiple-discharge flags are unresolved by a shared context."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep

reference = run_path(str(Path(__file__).with_name("rank-visible-check.py")))


class Event(NamedTuple):
    visible: tuple
    long: tuple | None
    a: int
    i: int
    d: int
    final: int


def events(left, site, right):
    previous = 0
    before_long = None
    transfer = 0
    for start, end in reference["runs"](bytes(map(bool, site))):
        u = int(right[start] > 0)
        assert u == transfer
        if not u and site[start] == 1:
            continue
        m = end - start
        a = left.count(0, start, end)
        multi = int(right.count(0, start, end) > 1)
        transfer = int(site[end - 1] > 1)
        schedule = (m, start - previous, u, transfer)
        long = None
        if m > 1:
            long = (m, -1 if before_long is None else start - before_long, u)
            before_long = end
        d = right.rfind(0, start, end - 1) - start + 1 if multi else 0
        final = (site[end - 1] - 1) * multi
        assert d + final == a * multi
        previous = end
        yield Event(schedule, long, a, multi, d, final)
    assert transfer == 0


def names(items):
    labels = {}
    return [labels.setdefault(item, len(labels) + 1) for item in items]


def expand(ids, step):
    return names(
        (
            ids[i - step] if i >= step else 0,
            c,
            ids[i + step] if i + step < len(ids) else 0,
        )
        for i, c in enumerate(ids)
    )


def unresolved(data, keys):
    # A conflict requires distinct values for each of the two projections.
    groups = {}
    for key, e in zip(keys, data, strict=True):
        a, i = groups.setdefault(key, (e.a, e.i))
        if a != e.a or i != e.i:
            groups[key] = (a if a == e.a else None, i if i == e.i else None)
    count = flags = 0
    for key, e in zip(keys, data, strict=True):
        a, i = groups[key]
        if a is not None:
            assert e.d - a * e.i + e.final == 0
        elif i is not None:
            assert e.d + e.final == i * e.a
        else:
            if e.visible[2:] == (1, 1):
                count += 1
                flags += e.i
    return count, flags


def check_site(data, stats):
    if not data:
        return
    stats["visible"] += len(data)
    stats["both"] += sum(e.visible[2:] == (1, 1) for e in data)
    stats["both_i"] += sum(e.i for e in data if e.visible[2:] == (1, 1))
    visible = names(e.visible for e in data)
    long = names(e.long for e in data if e.long)
    r = 0
    last = len(data)
    while True:
        stream = iter(long)
        keys = [
            (x, next(stream) if e.long else 0)
            for x, e in zip(visible, data, strict=True)
        ]
        count, flags = unresolved(data, keys)
        assert count <= last
        stats[r] += count
        stats["marks", r] += flags
        if not count:
            stats["radius"] = max(stats["radius"], r)
            return
        assert r < len(data)
        last = count
        r = max(1, 2 * r)
        visible = expand(visible, max(1, r // 2))
        long = expand(long, max(1, r // 2))


def check(n):
    columns = [bytearray() for _ in range(n)]
    row = (n,) + (0,) * (n - 1)
    while True:
        for column, x in zip(columns, row, strict=True):
            column.append(x)
        row = inverse_sweep(row)
        if row[0] == n:
            break
    columns.append(bytearray(len(columns[0])))
    stats = Counter()
    for j in range(1, n):
        check_site(list(events(*columns[j - 1 : j + 2])), stats)
    return [n, len(columns[0]), *(stats[k] for k in FIELDS)]


FIELDS = [
    "visible",
    "both",
    "both_i",
    0,
    ("marks", 0),
    1,
    ("marks", 1),
    2,
    4,
    8,
    16,
    32,
    "radius",
]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n period visible both both_i F0 marks0 F1 marks1 F2 F4 F8 F16 F32 radius")
    for n in args.widths or range(2, 37):
        print(*check(n), flush=True)
