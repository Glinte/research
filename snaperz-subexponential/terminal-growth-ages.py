"""Verify the marker coalescences and the two independent cycles in terminal-growth.md."""

import argparse
import json
import math
import subprocess

from prefix_ages import first_prime_length, next_oldest
from snaperz import sweep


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


def verify(m, date, old, q, k, period, program):
    x = timeline(m, date, old)
    w, v = x[old:q], x[q:]
    require(sum(w) == k-old and sum(v) == m-k)
    silent(w, period, 0, m == 178)
    silent(v, 2100, k-q, m == 178)
    if m == 210:
        require(first_prime_length(sweep(w+v)) == 8)
    print(m, old, math.lcm(period, 2100), flush=True)
    if program:
        raw = subprocess.check_output(
            [program, '--cap', '3000000000'],
            input=' '.join(map(str, x[:old]))+'\n', text=True)
        data = json.loads(raw)
        require(data['status'] == 'cap' and data['steps'] == 3000000000)
        print(m, 'no hit through date', date+data['steps'], flush=True)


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
