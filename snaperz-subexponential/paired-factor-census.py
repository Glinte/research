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


def pieces(x, y, radius, modulus=1):
    """Close each interval as late as possible, then begin the next one."""
    if 2*radius >= len(x):
        return 1
    a, b = names(x, radius), names(y, radius)
    # A reset at any cut only rotates the two labels independently.
    count, t, u, v = 1, radius, 0, 0
    bits = Bits()
    while t < len(x)-radius:
        left = (0, a[t], u) if x[t][3] < 0 else 0
        right = (1, b[t], v) if y[t][1] == 0 else 1
        g = int(x[t][1] >= 2 and y[t][1] == 0)
        try:
            bits.require(left, right, g)
        except Mixed:
            count += 1
            bits = Bits()
            u, v = 0, 0
            t += 2*radius
        else:
            u = (u+int(x[t][1] == 0)) % modulus
            v = (v+int(y[t][1] == 0)) % modulus
            t += 1
    return count


def least_radius(x, y, modulus=1, floor=0):
    """Maximum of floor and the minimum radius admitting one piece."""
    lo, hi = -1, floor
    if pieces(x, y, hi, modulus) == 1:
        return hi
    while True:
        lo, hi = hi, min(2*hi+1, len(x)//2)
        if pieces(x, y, hi, modulus) == 1:
            break
    while hi-lo > 1:
        mid = (lo+hi)//2
        if pieces(x, y, mid, modulus) == 1:
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('widths', type=int, nargs='+')
    parser.add_argument('--cap', type=int, default=200000)
    parser.add_argument('--modulus', type=int, default=1, help='power of two')
    parser.add_argument('--mark', type=int, help='test a single gap pair at radius n')
    parser.add_argument('--detail', action='store_true', help='also print each radius')
    args = parser.parse_args()
    modulus = args.modulus
    if modulus < 1 or modulus & (modulus-1):
        parser.error("modulus must be a power of two")
    for n in args.widths:
        if n < 6 or n % 2:
            parser.error('expected even widths of at least six')
        radii, pieces_at_n = [], []
        g = gaps(n, args.cap)
        if args.mark is not None:
            j = args.mark
            if not 1 <= j < len(g):
                parser.error('expected an interior mark')
            x, y = records(g[j-1]), records(g[j])
            print(n, j, *(pieces(x, y, n, 1 << k)
                          for k in range(modulus.bit_length())), flush=True)
            continue
        left = records(g[0])
        for raw in g[1:]:
            right = records(raw)
            floor = 0 if args.detail else max(radii, default=0)
            r = least_radius(left, right, modulus, floor)
            radii.append(r)
            pieces_at_n.append(1 if r <= n else pieces(left, right, n, modulus))
            left = right
        marks = radii if args.detail else [1+radii.index(max(radii))]
        print(n, len(g[0]), max(radii), max(pieces_at_n), *marks, flush=True)
