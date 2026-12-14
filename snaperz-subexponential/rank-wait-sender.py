"""Check positive waits by comparing adjacent marked masks on the sender's Q list."""

import argparse
from collections import Counter
from pathlib import Path
from runpy import run_path

reference = run_path(str(Path(__file__).with_name("rank-wait-subsequence.py")))
shifts = run_path(str(Path(__file__).with_name("rank-flux-erasure-split.py")))


def sender(mask):
    """Elapsed distances D and the lengths K of intervening non-Q stretches."""
    runs = reference["hits"](mask)
    ends, preceding, hits = [], [], []
    for i, x in enumerate(runs):
        if x.long:
            ends.append(x.end)
            preceding.append(runs[i-1].end)
            hits.append((x.positive, x.end-x.first))
    return ([(e-ends[i-1]) % len(mask) or len(mask) for i, e in enumerate(ends)],
            [(e-ends[i-1]) % len(mask) for i, e in enumerate(preceding)], hits)


def receiver(mask):
    """Read D by grouping, with v, Z and the long bit at the first hit."""
    runs = reference["hits"](mask)
    starts = [i for i, x in enumerate(runs) if (x.first-runs[i-1].end) % len(mask) > 1]
    ends = [runs[i-1].end for i in starts]
    d, keep, z, hits = [], [], [], []
    for j, i in enumerate(starts):
        x = runs[i]
        d.append((ends[(j+1) % len(ends)]-ends[j]) % len(mask) or len(mask))
        keep.append(x.positive and x.long)
        z.append((x.first-runs[i-1].end) % len(mask)-2+x.positive)
        last = runs[starts[(j+1) % len(starts)]-1]
        hits.append((x.positive, last.end-last.first))
    return d, keep, z, hits


def feasible(d, correction, z, left, right, x, y, length):
    """Keep x's sender entries with y's receiver entries for the whole window."""
    for j in range(length):
        u, v = x+j, y+j
        p, b = left[u]
        m = d[u]-z[v]
        gamma = right[v][1]
        if z[v] <= correction[u] or m < b or p != (m > b) or gamma < b-1:
            return False
        if p and j+1 < length:
            transfer = right[v+1][0] and correction[u+1] == 0
            if transfer != (gamma >= b):
                return False
    return True


def crossed(data, i, scale, k):
    """Test both one-sided shifts using the original letters after fast screening."""
    d, correction, z, left, right, output = data
    margin = scale*k
    start, end = i-margin, i+k+margin
    sender_changed, receiver_changed = set(), set()
    for t in range(max(-start, 1-k), min(len(d)-end, k-1)+1):
        if not t or d[start:end] != d[start+t:end+t]:
            continue
        if (any(output[j] and correction[j] != correction[j+t] for j in range(i, i+k))
                and feasible(d, correction, z, left, right, start+t, start, end-start)):
            sender_changed.add(-t)
        if (output[i:i+k] != output[i+t:i+k+t]
                and feasible(d, correction, z, left, right, start, start+t, end-start)):
            receiver_changed.add(t)
    paired = sum(t > 0 for t in sender_changed & receiver_changed)
    return bool(sender_changed and receiver_changed), paired


def changes(d, first, second, scale, k):
    margin = scale*k
    end = len(d)-margin
    if end <= margin:
        return set()
    context = d if not margin else [tuple(d[i-margin:i+margin+1:k])
                                   for i in range(margin, end)]
    pairs = [shifts["shifted"](context, values[margin:end], k) for values in (first, second)]
    return {i+margin for i in pairs[0] & pairs[1]}


def census(d, keep, z, correction, left, right, scales, stats):
    """Measure the plain test and its restriction to feasible crossings."""
    k = 1
    x = [gap if yes else 0 for yes, gap in zip(keep, z, strict=True)]
    data = d, correction, z, left, right, x
    assert feasible(*data[:5], 0, 0, len(d))
    y = correction
    while k <= len(d):
        for scale in scales:
            hard = changes(d, x, y, scale, k)
            if not hard:
                break
            stats[scale] += len(hard)
            stats["longest"] = max(stats["longest"], k)
            if scale <= 1:
                for i in hard:
                    verified, paired = crossed(data, i, scale, k)
                    stats["cross", scale] += verified
                    stats["paired", scale] = max(paired, stats["paired", scale])
        d, x, y = (shifts["doubled"](v, k) for v in (d, x, y))
        k *= 2


def check(n, scales):
    columns = reference["inverse_columns"](n)
    stats = Counter()
    previous = None
    for j in range(1, n):
        mask, truth = reference["inputs"](*columns[j-1:j+2])
        if previous is not None:
            d, k, left = sender(previous)
            elapsed, keep, z, right = receiver(mask)
            assert d == elapsed
            actual = [gap-amount for yes, gap, amount in zip(keep, z, k, strict=True) if yes]
            assert actual == [a for a, _ in truth if a]
            stats["groups"] += len(d)
            stats["positive"] += sum(keep)
            stats["adjusted"] += sum(yes and amount > 0 for yes, amount in zip(keep, k, strict=True))
            census(d, keep, z, k, left, right, scales, stats)
        previous = mask
    fields = ("groups", "positive", "adjusted", *scales, "longest", ("cross", 0), ("cross", 1))
    return n, *(stats[f] for f in fields), *(1+stats["paired", scale] for scale in (0, 1))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    scales = [0, 1, 2, 4, 8]
    print("n groups positive adjusted", *scales, "longest cross0 cross1 bound0 bound1")
    for n in args.widths or range(2, 37):
        print(*check(n, scales), flush=True)
