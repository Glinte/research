"""Measure nonblocking edge covers on actual gap records."""

from argparse import ArgumentParser
from pathlib import Path
from runpy import run_path

base = Path(__file__).parent
verifier = run_path(base / 'paired-factor-drift.py')
Bits, Mixed = verifier['Bits'], verifier['Mixed']
old = run_path(base / 'paired-verify-census.py')
gaps, names = old['gaps'], old['names']


def records(x):
    """Use only individual current gaps. The packed initial gap is at most one."""
    out = []
    free = 0
    for i, g in enumerate(x):
        free = 1-g if g < 2 else -1 if x[i-1] < 2 else -free
        out.append((x[i-1], g, x[(i+1) % len(x)], free))
    return out


def pieces(x, y, radius):
    """Close each interval as late as possible, then begin the next one."""
    if 2*radius >= len(x):
        return 1
    a, b = names(x, radius), names(y, radius)
    count, t = 1, radius
    bits = Bits()
    while t < len(x)-radius:
        left = (0, a[t]) if x[t][3] < 0 else 0
        right = (1, b[t]) if y[t][1] == 0 else 1
        g = int(x[t][1] >= 2 and y[t][1] == 0)
        try:
            bits.require(left, right, g)
        except Mixed:
            count += 1
            bits = Bits()
            t += 2*radius
        else:
            t += 1
    return count


def least_radius(x, y):
    lo, hi = -1, 0
    while pieces(x, y, hi) > 1:
        lo, hi = hi, min(2*hi+1, len(x)//2)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if pieces(x, y, mid) == 1:
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='+')
    parser.add_argument('--cap', type=int, default=200000)
    args = parser.parse_args()
    for n in args.widths:
        if n < 6 or n % 2:
            parser.error('expected even widths of at least six')
        radii, pieces_at_n = [], []
        g = gaps(n, args.cap)
        left = records(g[0])
        for raw in g[1:]:
            right = records(raw)
            radii.append(least_radius(left, right))
            pieces_at_n.append(pieces(left, right, n))
            left = right
        print(n, len(g[0]), max(radii), max(pieces_at_n), *radii, flush=True)
