"""Return gaps at cuts 8 modulo 16 and pile 392. See wall-reflection.md."""

import argparse
import json
from pathlib import Path

from reflection_bridge import contact_reflection_diagonal as reflect
from snaperz import sweep
from wall_kernels import exceptional_prefix
from wall_wait import (
    BLOCK,
    check_blocks,
    event,
    last_run,
    read_trace,
    save_points,
    search,
)

PILE = 392
OFFSET = 13


def source(h):
    """The reflection-fixed source Z on the ordinary width-h orbit."""
    if type(h) is not int or h < 24 or h % 16 != 8:
        raise ValueError("the cut must be at least 24 and congruent to 8 mod 16")
    return (1, h-3)+(0,)*(h-9)+(2,)+(0,)*6


def approach(h):
    """Check the short approach and return the last visit y and the wall input x."""
    z = source(h)
    if reflect(z) != z:
        raise ArithmeticError("the source must be fixed by contact reflection")
    hits = []
    x = z
    for t in range(1, h+434):
        x = sweep(x)
        if x[-1]:
            hits.append(t)
            y = x
    expected = sorted([h+30*i for i in range(15)]+[h+16+30*i for i in range(14)])
    if hits != expected or (435, x) != exceptional_prefix(h, PILE):
        raise ArithmeticError("unexpected approach to the wall input")
    return y, x


def report(h, y, gap, endpoint):
    """A first return from y proves a primitive period under two extra tests."""
    u = h+420
    wait = gap-OFFSET
    certified = gap > 2*u and endpoint == reflect(y)
    return {
        "cut": h,
        "pile": PILE,
        "gap": gap,
        "wait": wait,
        "last": last_run(h, PILE, wait).last,
        "period": 2*u+gap if certified else None,
        "visits": 58 if certified else None,
    }


def solve(engine, h, parity=False):
    """Search from the known visit 13 steps before the exceptional input."""
    y, _ = approach(h)
    found = search(engine, y, parity=parity)
    if found["status"] != "hit" or found["steps"] <= OFFSET:
        raise ArithmeticError("expected a return after the wall input")
    result = report(h, y, found["steps"], tuple(found["row"]))
    result["scanned"] = found.get("scanned", found["steps"])
    return result


def mirror(h, half):
    """Complete an empty half interval ending at a fixed point of reflection.

    This checks the geometry only. Each forward interval still needs a scan.
    """
    y, x = approach(h)
    if len(half) < 2 or half[0] != (0, x):
        raise ValueError("expected a nonempty interval from the wall input")
    m, w = half[-1]
    if any(v[-1] for _, v in half) or reflect(w) != w:
        raise ValueError("expected empty checkpoints and a fixed midpoint")
    rows = half+[(2*m-t, reflect(v)) for t, v in reversed(half[:-1])]
    end = rows[-1][1]
    for i in range(1, OFFSET+1):
        end = sweep(end)
        if bool(end[-1]) != (i == OFFSET):
            raise ValueError("unexpected visit after the reflected wall input")
    if end != reflect(y):
        raise ValueError("the return does not match the reflected visit")
    return rows+[(2*m+OFFSET, end)]


def record(path, engine, h, midpoint, block=BLOCK, parity=False):
    """Construct a full wall_wait trace from a proposed midpoint after x."""
    if type(midpoint) is not int or midpoint <= 0:
        raise ValueError("the midpoint must be a positive number of steps")
    _, x = approach(h)
    half = [(0, x)]
    t = 0
    while t < midpoint:
        size = min(block, midpoint-t)
        status, steps, x = event(engine, x, size, parity)
        if (status, steps) != ("cap", size):
            raise ValueError("the proposed half interval contains a visit")
        t += size
        half.append((t, x))
    return save_points(path, h, PILE, mirror(h, half))


def check(path, engine, jobs=1, parity=True):
    """Validate all rows, replaying only the unreflected intervals."""
    h, a, rows = read_trace(path)
    if a != PILE or len(rows) < 4 or len(rows) % 2:
        raise ValueError("expected a mirrored trace for pile 392")
    half = rows[:len(rows)//2]
    if rows != mirror(h, half):
        raise ValueError("inconsistent reflected checkpoints")
    check_blocks(half, engine, jobs, parity, final_hit=False)
    y, _ = approach(h)
    t, end = rows[-1]
    result = report(h, y, t+OFFSET, end)
    result["scanned"] = half[-1][0]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", type=Path)
    subs = parser.add_subparsers(dest="action", required=True)
    run = subs.add_parser("solve", help="find the first return from the preceding visit")
    run.add_argument("cut", type=int)
    run.add_argument("--parity", action="store_true")
    save = subs.add_parser("record", help="generate a trace from a candidate midpoint")
    save.add_argument("cut", type=int)
    save.add_argument("midpoint", type=int, help="steps from the exceptional input")
    save.add_argument("file", type=Path)
    save.add_argument("--block", type=int, default=BLOCK)
    save.add_argument("--parity", action="store_true")
    verify = subs.add_parser("check", help="replay the first half and verify reflection")
    verify.add_argument("file", type=Path)
    verify.add_argument("--jobs", type=int, default=1)
    verify.add_argument("--paired", action="store_true")
    args = parser.parse_args()
    engine = args.engine.resolve()
    if args.action == "check":
        result = check(args.file, engine, args.jobs, parity=not args.paired)
    elif args.action == "record":
        run = record(args.file, engine, args.cut, args.midpoint, args.block, args.parity)
        result = run._asdict()
    else:
        result = solve(engine, args.cut, args.parity)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
