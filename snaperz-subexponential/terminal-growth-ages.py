"""Verify the marker coalescences and the two independent cycles in terminal-growth.md."""

import argparse
import json
import math
from pathlib import Path
import runpy
import subprocess

from crossing_duality import retiming_word
from prefix_ages import first_prime_length, next_oldest
from snaperz import sweep

CounterAtRank = runpy.run_path(str(Path(__file__).with_name('terminal-growth.py')))['CounterAtRank']
lower = runpy.run_path(str(Path(__file__).with_name('terminal-growth-verify.py')))['lower']


def require(test):
    if not test:
        raise AssertionError("incorrect marker or cycle certificate")


def paired_merge(m, phase, stop, width):
    """Compare markers begun at packed and just before a specified visit."""
    x = (1,)*m
    a, b = m-1, m
    for t in range(1, max(stop, 3618)+1):
        x = sweep(x)
        a -= bool(x[a-1])
        if t >= phase:
            b -= bool(x[b-1])
        if t == phase:
            require(x[-1] == 1)
        if phase < t <= 3618:
            require(x[-1] == 0)
        if t == stop:
            require(a == b == width)


def short_suffix():
    v = (5, 1, 0, 0, 0, 0)
    waits = []
    for _ in range(14):
        y = v
        h = 0
        while y and h < 20:
            y = sweep(y)
            if y[-1]:
                y = y[:-1]
            h += 1
        require(not y)
        waits.append(h)
        v = sweep(v)
    require(waits[0] == 13 and max(waits) == 19)


def timeline(m, date, oldest):
    """Use all-one dates, including position zero in the initial terminal count."""
    x = (1,)*m
    first = 1
    marker = m-1
    later = None
    h = 439773
    visits = 1
    for t in range(1, h+20):
        x = sweep(x)
        visits += x[-1]
        if t == 3618:
            require(visits == 394 and x[-1] == 1)
        if t <= date:
            first = next_oldest(first, x)
            if t == date:
                require(first == oldest and not x[first-1])
                split = x
        if t <= h:
            marker -= bool(x[marker-1])
            require((marker == 0) == (t == h))
        if t == 3617:
            later = m
        if 3618 <= t <= 3659:
            later -= bool(x[later-1])
            if t == 3659:
                require(later == marker == m-26)
    require(visits == 394)
    return split


def silent(x, period, slack, prime):
    """No rightmost-site hit. Optionally require strict surplus on odd phases."""
    y = x
    for t in range(period):
        require((t == 0 or y != x) and y[-1] == 0)
        if t % 2 and prime:
            height = slack
            for a in y[:-1]:
                height += a-1
                require(height > 0)
            require(height+y[-1]-1 >= 0)
        y = sweep(y)
    require(y == x)


def phases(y, m):
    """Find a minimum maximum-period partition, then check its reflection phases."""
    tables = {
        178: [(15, 18, 124, 73), (15, 16, 332, 19), (9, 8, 30, 11),
              (7, 8, 4, 1), (15, 12, 14, 1), (15, 14, 100, 5)],
        210: [(42, 42, 12894, 4905), (10, 10, 16, 7),
              (27, 28, 210, 147), (15, 14, 100, 71)]
    }
    data = []
    mass = 0
    for z, p in CounterAtRank().pieces(y, 10**12):
        require(p is not None)
        dual = retiming_word(z)
        row = z
        for t in range(p):
            if row == dual:
                data.append((len(z), sum(z), p, (mass+t) % p))
                break
            row = sweep(row)
        mass += sum(z)
    require(data == tables[m])


def verify(m, date, old, q, k, period, program):
    x = timeline(m, date, old)
    w, v = x[old:q], x[q:]
    require(sum(w) == k-old and sum(v) == m-k)
    silent(w, period, 0, m == 178)
    silent(v, 2100, k-q, m == 178)
    phases(w+v, m)
    require(v[0] and not w[-1] and sum(x[:q]) == k)
    require(CounterAtRank().reflection_phase(v) is None)
    if m == 210:
        require(first_prime_length(sweep(w+v)) == 8)
    print(m, old, math.lcm(period, 2100), flush=True)
    if program:
        raw = subprocess.check_output(
            [program, '--cap', '3000000000'],
            input=' '.join(map(str, x[:old]))+'\n', text=True)
        data = json.loads(raw)
        require(data['status'] == 'cap' and data['steps'] == 3000000000)
        # A first terminal hit of z is also a visit of rank old to
        # site old-1 on the full lap. Its all-one date must be even.
        last = date+data['steps']
        require(not last % 2 and not old % 2)
        print(m, 'no hit through date', last, lower(m, k, last+2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--long', metavar='EVENTS', help='also run the capped left queries')
    args = parser.parse_args()
    short_suffix()
    for m in (114, 146):
        paired_merge(m, 3618, 3659, m-26)
        paired_merge(m+6, 3502, 3563, m-26)
    timeline(146, 368556, 146)
    verify(178, 366846, 102, 132, 136, 10292, args.long)
    verify(210, 367172, 116, 168, 168, 103152, args.long)
