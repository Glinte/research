"""Check the two-way discharge relay and count retained marks on packed laps."""

import argparse
from collections import Counter
from typing import NamedTuple

from arithmetic_return_family import inverse_sweep


class Record(NamedTuple):
    m: int
    star: int
    a: int
    u: int
    t: int
    multi: bool
    before: bool
    after: bool

    def mirror(self):
        return Record(
            self.star, self.m, self.a, self.t, self.u, self.multi, self.after, self.before
        )


def records(left, site, right, beyond):
    start = None
    for end, x in enumerate(site):
        if x:
            if start is None:
                start = end
            continue
        if start is None:
            continue
        u = int(right[start] > 0)
        t = int(right[end] > 0)
        if u or site[start] > 1:
            a = left.count(0, start, end)
            before = right[start-1] == 1 and not beyond[start-1]
            after = right[end] == 1 and not beyond[end]
            yield Record(end-start, a+site[start], a, u, t,
                         right.count(0, start, end) > 1, before, after)
        start = None


def chains(events):
    chain = []
    for i, record in enumerate(events):
        if not (record.u and record.t):
            if chain:
                yield chain
                chain = []
            continue
        if record.m == record.star == 2:
            continue
        if chain and (record.m != 4 or events[chain[-1]].star != 4):
            yield chain
            chain = []
        chain.append(i)
    if chain:
        yield chain


def labels(events):
    marked = bytearray(len(events))
    for group in chains(events):
        middle = len(group) // 2
        for index in {group[middle], group[-1-middle]}:
            marked[index] = events[index].multi
    return marked


def check_site(events, counts):
    marks = labels(events)
    assert marks == marks[::-1]
    previous = False
    for r, opposite in zip(events, reversed(events), strict=True):
        assert r.mirror()[:6] == opposite[:6]
        assert previous == r.before
        previous = r.after
        if not r.u or not r.t:
            continue
        if r.m == 4:
            assert r.before == r.multi
        if r.star == 4:
            assert r.after == r.multi
        if r.m == r.star == 2:
            assert not r.multi and r.before == r.after
        counts["cells"] += 1
        counts["initial"] += r.multi
    counts["retained"] += sum(marks)
    for group in chains(events):
        flag = any(marks[i] for i in group)
        assert all(events[i].multi == flag for i in group)
        if flag:
            counts["longest"] = max(counts["longest"], len(group))
            counts["spanning"] += int(group[-1] - group[0] + 1 > len(group))


def check(n):
    columns = [bytearray() for _ in range(n)]
    row = (n,) + (0,) * (n-1)
    while True:
        for x, v in zip(columns, row, strict=True):
            x.append(v)
        row = inverse_sweep(row)
        if row[0] == n:
            break
    for x in columns:
        x.append(0)
    columns.extend([bytearray(len(columns[0]))] * 2)
    counts = Counter()
    for j in range(1, n):
        check_site(list(records(*columns[j-1:j+3])), counts)
    print(n, counts)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int, default=range(2, 32))
    args = parser.parse_args()
    for n in args.widths:
        check(n)
