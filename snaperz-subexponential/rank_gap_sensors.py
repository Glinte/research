"""What remains of productive events after deleting just the full-width rows?"""

from math import prod
from typing import NamedTuple

from frontier_six import compile_six
from local_history_feedback import MARKER
from local_history_spectrum import build, clock, port
from period_spectrum import counter
from rank_cover import contacts
from rank_gap_leaves import cycle, retimed
from rank_gap_root import Event
from rank_gap_widths import CASES, ages, isolate, period


def shape(history, t):
    """Leaf path with relative event times, from first-component widths alone."""
    p = len(history)
    n = len(history[0])

    def width(left, right):
        # The age vector is nondecreasing. All ages are < p.
        return sum(d <= right-left for d in history[right % p])

    left = right = t
    path = []
    a = 1
    while True:
        b = width(left, right)
        path.append((a, b, left-t, right-t))
        if b == n:
            return tuple(path)
        # With the current interval included, growing beyond b is
        # equivalent to encountering a contact at cut b.
        u = left-1
        while width(u, right) == b:
            u -= 1
        v = right+1
        while width(left, v) == b:
            v += 1
        a, left, right = b, u+1, v


def projection(rows):
    """All windows, all productive paths and every proper vertex row."""
    f = ages(rows)
    n = len(rows[0])
    out = []
    for t, profile in enumerate(f):
        path = shape(f, t)
        labels = tuple(rows[(t+r) % len(rows)][:b] for _, b, _, r in path if b < n)
        out.append((profile, path, labels))
    return out


def decode(row, a):
    """Unpruned event at cut a whose witness contains the indicated output.

    The supplied prefix must cover the entire event and be isolated over
    its witness. This literal decoder is only for the alphabet bound.
    """
    orbit = cycle(row)
    p = len(orbit)
    mask = 1 << a
    r = next(j for j in range(-1, -p-1, -1) if contacts(orbit[j]) & mask)
    t = next(j for j in range(p) if contacts(orbit[j]) & mask)
    seen = 0
    for j in range(r+1, t+1):
        seen |= contacts(orbit[j])
    b = next((i for i in range(1, len(row)) if not seen >> i & 1), len(row))
    return Event(a, orbit[t][:b]) if a < b else None


def visible_interval(b, s, end, width, row, root=False):
    """Events retained by the strict-record test on (s,end].

    width(i,j) gives the first component width on inclusive outputs i..j.
    Each answer records its preceding contact too. Set end = u-1 for
    children of a parent at u. At the root end can exceed the period.
    """
    level = t = s
    while t < end:
        lo, hi = t, t+1
        while width(level+1, hi) < b:
            if hi == end:
                return
            lo, hi = hi, min(end, t+2*(hi-t))
        while lo+1 < hi:
            mid = (lo+hi)//2
            if width(level+1, mid) < b:
                lo = mid
            else:
                hi = mid
        t = hi
        lo, hi = level+1, t+1
        while lo+1 < hi:
            mid = (lo+hi)//2
            if width(mid, t) >= b:
                lo = mid
            else:
                hi = mid
        new = lo
        x = row(t)[:b]
        group = []
        while level < new:
            a = width(level+1, t-1) if level < t-1 else 1
            lo, hi = level, new
            while lo+1 < hi:
                mid = (lo+hi)//2
                if mid == t-1:
                    value = 1
                else:
                    value = width(mid+1, t-1)
                if value >= a:
                    lo = mid
                else:
                    hi = mid
            # The first block can have started before s.
            if level != s or not s or width(s, t-1) > a:
                group.append((Event(a, x), t, level))
            level = lo+1
        yield from reversed(group)
        if root and not x[-1]:
            return


def statistics(case):
    rows = isolate(case)
    obs = projection(rows)
    labels = [retimed(rows, t) for t in range(len(rows))]
    proper = {(a, x) for _, path, words in obs
              for (a, _, _, _), x in zip(path[:-1], words, strict=True)}
    full = sum(len(v.row) == case.width for v in labels)
    width = max((len(x) for a, x in proper), default=0)
    return (len(rows), width, period(obs), len(proper)+full, len(set(labels)), full)


def delay(bits, second=False):
    """Controller and tape bits of one scanner with a single active pass."""
    program = compile_six(counter(bits))
    length = program.length
    miss = length//2 if second else 0
    a = iter(int(i != miss) for i in range(1, length))
    values = tuple(0 if p.lane else next(a) for p in program.ports)
    return program, (int(miss != 0), 0, values)


def delay_tape(bits, second=False):
    program, (_, _, values) = delay(bits, second)
    yield MARKER
    for p, x in zip(program.ports, values, strict=True):
        yield port(p.lane, p.nonlinear, x)


class Hidden(NamedTuple):
    width: int
    visible_period: int
    moduli: tuple

    @property
    def period(self):
        return self.visible_period*prod(self.moduli)

    def remaining(self, queries):
        """Least number of indistinguishable marked rows after this many sensors."""
        if queries < 0:
            raise ValueError("nonnegative sensor count required")
        return prod(sorted(self.moduli, reverse=True)[queries:])


def hidden(bits, count):
    """Two delay scanners, one unit scanner, then the active spectrum product."""
    suffix = build(bits, count)
    c = clock(bits)
    return Hidden(3*c.width+suffix.width, c.application, suffix.moduli[::2])


if __name__ == "__main__":
    print("n cut period proper_width visible_period M K full")
    for case in CASES:
        print(case.n, case.cut, *statistics(case))
    print("bits n scanner_moduli visible_period hidden_bits half_observed_bits")
    for b in (5, 10, 15):
        r = (2**b-1)//b
        x = hidden(b, r)
        print(b, x.width, r, x.visible_period,
              x.remaining(0).bit_length(), x.remaining(r//2).bit_length())
