"""Look up or verify aggregate transfers over the two certified time windows."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from functools import cache
from pathlib import Path
from typing import NamedTuple

from parity_layers import flips, pack
from wall_window import LONG, SHORT, count

RULES = {475: SHORT, 246317: LONG}
PATH = Path(__file__).parent/"results"/"wall-window.jsonl"


class Totals(NamedTuple):
    visits: int
    pulls: int
    mass: int
    pushes: int


@cache
def table():
    with PATH.open() as f:
        return {(n, t): Totals(*v) for n, t, *v in map(json.loads, f)}


def lookup(n, t):
    """Recover one row using the exact increment for each additional period."""
    if type(t) is not int or t not in RULES:
        raise ValueError("the table is for 475 and 246317 sweeps")
    k, d, _ = RULES[t]
    if type(n) is not int or n < k:
        raise ValueError(f"the table starts at width {k}")
    q, r = divmod(n-k, d)
    data = table()
    values = zip(data[k+r, t], data[k+d, t], data[k, t], strict=True)
    return Totals(*(x+q*(y-z) for x, y, z in values))


def _record(n, t):
    """Direct terminal bits from two rank layers per sweep, without folding."""
    if n == 1:
        return bytes([1])*t
    word = pack([0]*(n-1)+[n])
    mask = (1 << (2*n-1))-1
    out = bytearray()
    for i in range(1, n+t):
        word ^= flips(word, (n-1)%2, mask)
        word ^= flips(word, n%2, mask)
        if i >= n:
            out.append((word >> (2*n-3) & 1) ^ (n%2))
    return bytes(out)


def terminal_record(n, t):
    """All last-site bits in the first t sweeps from the all-ones phase."""
    if type(n) is not int or n < 1:
        raise ValueError("width must be positive")
    if type(t) is not int or not 0 <= t <= max(RULES):
        raise ValueError("the certified horizon is 0 through 246317")
    k = (SHORT if t <= 475 else LONG).start
    if n >= k:
        n = k+(n-k)%32
    return _record(n, t)


def _verify_record(case):
    n, t = case
    a = _record(n, t)
    if a.count(1) != lookup(n, t).visits:
        raise ValueError(f"mismatched visit count at width {n}")
    if a != _record(n+32, t) or a.count(1) != lookup(n+32, t).visits:
        raise ValueError(f"terminal records differ at widths {n} and {n+32}")


def build(engine, jobs=1, *, two_blocks=False):
    """Return all required rows by direct simulation, optionally an extra block."""
    cases = [(n, t) for t, (k, d, _) in RULES.items()
             for n in range(k, k+(2*d if two_blocks else d+1))]

    def measure(case):
        n, t = case
        p = count(engine, n, t)
        if p.extra:
            raise ArithmeticError("the reference computation must be uncompressed")
        return n, t, p.visits, *p.totals()[1:]

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        yield from pool.map(measure, cases)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="action", required=True)
    query = subs.add_parser("lookup")
    query.add_argument("width", type=int)
    query.add_argument("steps", type=int, choices=RULES)
    words = subs.add_parser("records", help="compare terminal bits by the independent rank rule")
    words.add_argument("--jobs", type=int, default=1)
    for action in ("build", "check"):
        sub = subs.add_parser(action)
        sub.add_argument("engine", type=Path)
        sub.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.action == "lookup":
        print(json.dumps(lookup(args.width, args.steps)._asdict()))
    elif args.action == "records":
        cases = [(w.start+r, t) for t, w in RULES.items() for r in range(32)]
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            for _ in pool.map(_verify_record, cases):
                pass
        print(f"Verified {len(cases)} pairs of terminal records")
    elif args.action == "build":
        for row in build(args.engine.resolve(), args.jobs):
            print(json.dumps(row), flush=True)
    else:
        checked = 0
        for n, t, *values in build(args.engine.resolve(), args.jobs, two_blocks=True):
            if lookup(n, t) != tuple(values):
                raise ValueError(f"incorrect totals at width {n} after {t} sweeps")
            checked += 1
        print(f"Verified {checked} widths and horizons")


if __name__ == "__main__":
    main()
