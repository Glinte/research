"""Check the rank intervals in terminal-growth.md with the C++ event clock."""

import argparse
import json
from pathlib import Path
import runpy
import subprocess

from crossing_duality import retiming_word
from rank_shadow_gap import six
from snaperz import sweep

split = runpy.run_path(str(Path(__file__).with_name('terminal-growth.py')))['split']


def event(program, x, tail, cap, status='cap'):
    raw = subprocess.check_output(
        [program, '--tail', str(tail), '--cap', str(cap)],
        input=' '.join(map(str, x))+'\n', text=True)
    data = json.loads(raw)
    if data['status'] != status or data['steps'] != cap:
        raise AssertionError((status, cap, data))
    return tuple(data['row'])


def cycle(cut, period, dual_at):
    """The right side never visits the last site and has the claimed phase."""
    v = cut.right
    dual = retiming_word(v)
    y = v
    rows = []
    for i in range(period):
        if (i and y == v) or y[-1] or (y == dual) != (i == dual_at):
            raise AssertionError((i, y))
        rows.append(y)
        y = sweep(y)
    if y != v:
        raise AssertionError("incorrect period")
    return rows


def start(program, n, k, t, q, period, dual):
    x = event(program, six(n).prefix, 1, t-3618)
    cut = split(x, k)
    if cut is None or cut.q != q:
        raise AssertionError("incorrect cut")
    return cut, cycle(cut, period, dual)


def lower(n, k, end):
    """Here end is a lower bound on the next threshold date in all-one time."""
    t = n-1+end
    p = 2*t-(n-k)
    larger = min(p+6+(2*n-p) % 14, 2*t+6)
    return dict(width=n, period_at_least=p, extended_at_least=larger)


def check(program, long):
    cut, rows = start(program, 146, 142, 9120, 140, 6, 1)
    if long:
        steps = 1141754911-9120
        left = event(program, cut.left, cut.threshold, steps)
        x = left[:cut.q]+rows[steps % len(rows)]
        cut = split(x, 130)
        if cut is None or cut.q != 127:
            raise AssertionError("incorrect second cut")
        rows = cycle(cut, 174, 41)
        length = 3640088919-1141754911
        end = event(program, cut.left, cut.threshold, length, 'hit')
        shift = rows[(length-1) % len(rows)]
        if shift == rows[41] or cut.reflected(end, shift):
            raise AssertionError("unexpected midpoint")
        print(lower(146, 130, 3640088919), flush=True)

    for n, k, q, t, stop in [(178, 136, 132, 299476, 3000300000),
                              (210, 168, 168, 8016, 3000009000)]:
        cut, _ = start(program, n, k, t, q, 2100, None)
        if long:
            event(program, cut.left, cut.threshold, stop-t)
            print(lower(n, k, stop+1), flush=True)
    if not long:
        print("checked the three short starts and their autonomous cycles")


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('program', help='compiled event_clock.cpp')
    parser.add_argument('--long', action='store_true', help='scan all three billion-step examples')
    args = parser.parse_args()
    check(args.program, args.long)
