"""Verify the two telescoping equations and bound optional patterns under H repetitions."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path

from rank_wait_positive import reference

doubled = run_path(str(Path(__file__).with_name("rank-flux-erasure-split.py")))["doubled"]


def outgoing(mask):
    """Measure Z and m on the next mask with no sender information."""
    groups = []
    for run in reference["hits"](mask):
        if groups and groups[-1][1] == run.first:
            groups[-1] = groups[-1][0], run.end+1
        else:
            groups.append((run.first-1+run.positive, run.end+1))
    return [((start-groups[i-1][1]) % len(mask), stop-start)
            for i, (start, stop) in enumerate(groups)]


def check_sums(indices, q, lengths, gaps, other, code, reverse):
    """In either orientation, telescope over all the slots through each cut."""
    cuts = [i for i in indices if q[i]]
    assert len(cuts) == len(code)
    records = reference["blocks"](list(indices), [q[i] for i in indices])
    for j, items in enumerate(records):
        z, m = code[j]
        b = lengths[cuts[j]]
        prev = lengths[cuts[j-1]]
        total = sum(gaps[(i+reverse) % len(q)] for i in items)
        back = sum(other[(i+reverse) % len(q)] for i in items)
        assert z+m == total+len(items)-1+b
        assert back+len(items)-1 == z+m-prev-(m-code[j-1][1])


def readings(mask, right, expected):
    runs = [h for h in reference["hits"](mask) if h.long or not h.positive]
    n = len(runs)
    p = [h.positive for h in runs]
    q = [h.long for h in runs]
    w = q[::-1]
    gap = [(h.first-runs[i-1].end) % len(mask) for i, h in enumerate(runs)]
    mirror = [gap[-i] for i in range(n)]
    b = [h.end-h.first for h in runs]
    height = b[::-1]
    code = outgoing(right)
    check_sums(range(n), q, b, gap, mirror, code, False)
    check_sums(range(n-1, -1, -1), w, height, mirror, gap, code, True)
    if not any(p) or all(p):
        return []

    forward = iter(code)
    backward = reversed(code)
    front = [next(forward) if bit else None for bit in q]
    back = [next(backward) if bit else None for bit in w]
    cuts = [bit and not p[(i+1) % n] for i, bit in enumerate(p)]
    out = []
    for record in reference["blocks"](list(range(n)), cuts):
        t = next(j for j, i in enumerate(record) if p[i])
        ordinary = list(record[:t])
        positive = list(record[t:])
        first, last = ordinary[0], ordinary[-1]
        assert all(p[i] for i in positive)
        assert p[first-1]
        for i in ordinary[1:]:
            assert q[i] == w[i-1] and gap[i] == mirror[i]
            if gap[i] == 1:
                assert b[i-1] == height[i]
        section = positive+[(record[-1]+1) % n]
        span = sum(gap[i] for i in section)
        assert span == sum(mirror[i] for i in section)
        key = (tuple((gap[i], q[i], b[i-1] if gap[i] == 1 else None)
                     for i in ordinary[1:]), len(positive), span)
        out.append((key, q[first], w[last]))

        wait = empty = 0
        for i in record:
            if i != first:
                wait += gap[i]-mirror[i]
            assert (wait, q[i]) == expected[i]
            if front[i]:
                assert front[i][1] == wait+b[i]
            if back[i]:
                assert back[i][1] == wait+height[i]
            empty += gap[i]-wait
            if i == positive[0]:
                a = sum(front[j][0]+1 for j in ordinary+[i] if q[j])
                r = sum(back[j][0]+1 for j in [first-1]+ordinary if w[j])
                assert empty+t+1 == a == r
            elif p[i]:
                assert gap[i]-wait == front[i][0] == back[i-1][0]
    return out


def bounds(blocks, radii, stats):
    """Count optional windows for fixed H neighborhoods, even on different stretches."""
    if not blocks:
        return
    n = len(blocks)
    h, s, t = map(list, zip(*blocks, strict=True))
    slack = [0]
    for _, length, span in h:
        assert span >= 2*length+1
        slack.append(slack[-1]+(span > 2*length+1))
    k = 1
    while 2*radii[0]*k <= n:
        if k >= 2:
            for radius in radii:
                if 2*radius*k > n:
                    break
                groups = {}
                for i in range(radius*k, n-radius*k+1):
                    if slack[i+k] == slack[i-k]:
                        continue
                    key = tuple(h[i-radius*k:i+radius*k:k])
                    a, b = groups.setdefault(key, (set(), set()))
                    a.add((s[i-k], s[i]))
                    b.add((t[i-k], t[i]))
                for a, b in groups.values():
                    stats[radius] = max(stats[radius], min(len(a), len(b)))
        h, s, t = (doubled(word, k) for word in (h, s, t))
        k *= 2


def check(n, radii):
    columns = reference["inverse_columns"](n)
    stats = Counter({r: 1 for r in radii})
    previous = None
    for j in range(1, n+1):
        if j != n:
            mask, truth = reference["inputs"](*columns[j-1:j+2])
        else:
            mask, truth = bytearray(len(columns[0])), []
        if previous is not None:
            incoming, expected = previous
            data = readings(incoming, mask, expected)
            stats["blocks"] += len(data)
            bounds(data, radii, stats)
        previous = mask, truth
    return n, stats["blocks"], *(stats[r] for r in radii)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    radii = [1, 2, 4, 9]
    print("n blocks", *radii)
    for n in args.widths or range(2, 37):
        print(*check(n, radii), flush=True)
