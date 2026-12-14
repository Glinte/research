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
    ends, preceding = [], []
    for i, x in enumerate(runs):
        if x.long:
            ends.append(x.end)
            preceding.append(runs[i-1].end)
    return ([(e-ends[i-1]) % len(mask) or len(mask) for i, e in enumerate(ends)],
            [(e-ends[i-1]) % len(mask) for i, e in enumerate(preceding)])


def receiver(mask):
    """Read D by grouping, with v, Z and the long bit at the first hit."""
    runs = reference["hits"](mask)
    starts = [i for i, x in enumerate(runs) if (x.first-runs[i-1].end) % len(mask) > 1]
    ends = [runs[i-1].end for i in starts]
    d, keep, z = [], [], []
    for j, i in enumerate(starts):
        x = runs[i]
        d.append((ends[(j+1) % len(ends)]-ends[j]) % len(mask) or len(mask))
        keep.append(x.positive and x.long)
        z.append((x.first-runs[i-1].end) % len(mask)-2+x.positive)
    return d, keep, z


def changes(d, first, second, scale, k):
    margin = scale*k
    end = len(d)-margin
    if end <= margin:
        return set()
    context = d if not margin else [tuple(d[i-margin:i+margin+1:k])
                                   for i in range(margin, end)]
    pairs = [shifts["shifted"](context, values[margin:end], k) for values in (first, second)]
    return {i+margin for i in pairs[0] & pairs[1]}


def census(d, keep, z, correction, scales, stats):
    """Measure a sufficient condition without filtering out masked corrections."""
    k = 1
    x = [(yes, gap if yes else 0) for yes, gap in zip(keep, z, strict=True)]
    y = correction
    while k <= len(d):
        for scale in scales:
            hard = changes(d, x, y, scale, k)
            if not hard:
                break
            stats[scale] += len(hard)
            stats["longest"] = max(stats["longest"], k)
        d, x, y = (shifts["doubled"](v, k) for v in (d, x, y))
        k *= 2


def check(n, scales):
    columns = reference["inverse_columns"](n)
    stats = Counter()
    previous = None
    for j in range(1, n):
        mask, truth = reference["inputs"](*columns[j-1:j+2])
        if previous is not None:
            d, k = sender(previous)
            elapsed, keep, z = receiver(mask)
            assert d == elapsed
            actual = [gap-amount for yes, gap, amount in zip(keep, z, k, strict=True) if yes]
            assert actual == [a for a, _ in truth if a]
            stats["groups"] += len(d)
            stats["positive"] += sum(keep)
            stats["adjusted"] += sum(yes and amount > 0 for yes, amount in zip(keep, k, strict=True))
            census(d, keep, z, k, scales, stats)
        previous = mask
    return n, *(stats[f] for f in ("groups", "positive", "adjusted", *scales, "longest"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", nargs="*", type=int)
    args = parser.parse_args()
    scales = [0, 1, 2, 4, 8]
    print("n groups positive adjusted", *scales, "longest")
    for n in args.widths or range(2, 37):
        print(*check(n, scales), flush=True)
