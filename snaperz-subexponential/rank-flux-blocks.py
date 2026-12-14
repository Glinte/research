"""Restore sole-discharge labels using the two bare summaries at each edge."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path
from typing import NamedTuple

directory = Path(__file__).parent
waits = run_path(str(directory/"rank-flux-waits.py"))
sole = run_path(str(directory/"rank-flux-sole.py"))
flux = waits["flux"]


class Entry(NamedTuple):
    gap: int
    b: int
    flag: int
    a: int
    u: int


def erase(mask):
    return bytes(0 if x == 4 else min(3, x) for x in mask)


def summary(mask, c):
    word = waits["read"](mask)
    ids = [i for i, x in enumerate(word) if x.tag != 4]
    if not ids:
        assert not any(c)
        return [Entry(-1, 1, 4, -1, 0)]*len(word)
    bare = erase(mask)
    starts = [int(x.tag == 5) for x in word if x.tag != 4]
    left = flux["read"](bare)
    offsets = sole["plain_c"](bare, starts, bytes(map(bool, c)))
    result = []
    for k, i in enumerate(ids):
        count = (i-ids[k-1]-1) % len(word)
        entry = left[k]
        phase = starts[k] if entry.multiple else int(entry.b+offsets[k] > 1)
        result.extend([Entry(-1, 1, 4, -1, 0)]*count)
        result.append(Entry(entry.gap, entry.b, word[i].tag, offsets[k], phase))
    # Align cyclically if there were waits after the final surviving run.
    trailing = len(word)-1-ids[-1]
    return result[trailing:]+result[:trailing]


def sender_records(entries):
    # The left site knows durations and u but no individual right hits.
    index = [i for i, x in enumerate(entries) if x.flag != 4]
    kept = [entries[i] for i in index]
    q = [i for i, x in enumerate(kept) if x.a+x.b > 1]
    items = []
    for j, i in enumerate(q):
        n = len(kept)
        steps = (i-q[j-1]) % n or n
        elapsed = sum(kept[i-t].gap+kept[i-t].b for t in range(steps))
        items.append((elapsed, kept[i].a+kept[i].b, kept[i].u))
    ends = [i for i, (_, m, _) in enumerate(items) if m > 2]
    if not ends:
        return []
    starts = sorted((i+1) % len(items) for i in ends)
    return [items[i:k] if i < k else items[i:]+items[:k]
            for i, k in zip(starts, starts[1:]+starts[:1], strict=True)]


def tiny(x):
    return x.b == 1 and x.flag != 1


def split(entries):
    # The right summary has no gap lengths near a deleted wait.
    starts = [i for i, x in enumerate(entries)
              if not tiny(entries[i-1]) and (x.flag == 4 or x.gap > 1)]
    return [entries[i:k] if i < k else entries[i:]+entries[:k]
            for i, k in zip(starts, starts[1:]+starts[:1], strict=True)]


def check_site(sender, right, mask, full, stats):
    raw = [Entry(r.r, r.b, r.tag, -1, -1) for r in waits["read"](mask)]
    target = waits["read"](full)
    center = split(raw)
    if not center:
        assert all(x.b == 1 for x in raw)
        assert [x.flag for x in raw] == [x.tag for x in target]
        return
    left = sender_records(sender)
    other = split(right)
    assert len(center) == len(left) == len(other)
    first = next(i for i, x in enumerate(raw) if not tiny(raw[i-1]) and x.gap > 1)
    target = target[first:]+target[:first]
    output = []
    for block, s, t in zip(center, left, other, strict=True):
        # The partition at R > 1 is private to the central and left readings.
        starts = [i for i, x in enumerate(block) if x.gap > 1]
        ends = starts[1:]+[len(block)]
        data = [(x.b, x.flag) for x in block]
        distances = [sum(x.gap+x.b for x in block[i:j])
                     for i, j in zip(starts, ends, strict=True)]
        assert distances == [d for d, _, _ in s]
        assert data == [(x.b, x.flag) for x in t]
        stats["blocks"] += 1
        stats["merged"] += len(s)-1
        stats["max_groups"] = max(stats["max_groups"], len(s))
        from_left = []
        for (i, end, (_, m, phase)) in zip(starts, ends, s, strict=True):
            length = sum(x.b+1 for x in block[i:end])
            assert length+1-m == phase
            from_left.extend([phase]+[0]*(end-i-1))
        from_right = [int(x.flag == 4 or x.a > 0) for x in t]
        assert from_left == from_right
        for (b, flag), phase in zip(data, from_left, strict=True):
            if flag == 1 and phase:
                assert b > 1
                flag = 2
                stats["restored"] += 1
            output.append(flag)
    assert output == [x.tag for x in target]


def check(n):
    rows = flux["layers"]["reference"]["lap"](n)
    columns = [bytes(v) for v in zip(*rows, strict=True)]+[bytes(len(rows))]
    stats = Counter()
    sender = None
    for j in range(1, n):
        original = flux["mark"](*columns[j-1:j+2])
        full = waits["move_to_hit"](original)
        # 3 and 5 distinguish the two phases on multiple discharges.
        actual = list(flux["runs"](bytes(map(bool, columns[j]))))
        hits = list(flux["runs"](bytes(map(bool, full))))
        for (g, _), (t, _) in zip(actual, hits, strict=True):
            if full[t] == 3 and columns[j+1][g]:
                full[t] = 5
        reduced = bytearray(full)
        for t, e in hits:
            if full[t] == 2 and e-t > 1:
                reduced[t] = 1
        c = bytes(bool(x and u) for x, u in zip(columns[j], columns[j+1], strict=True))
        right = summary(reduced, c)
        if sender is not None:
            check_site(sender, right, reduced, full, stats)
        sender = right
    return [n, *(stats[f] for f in FIELDS)]


FIELDS = ["blocks", "merged", "max_groups", "restored"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    print("n", *FIELDS)
    for n in args.widths or range(2, 37):
        print(*check(n))
