"""Two clocks on the right word in last-prime coordinates."""

from collections import Counter
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from prime_slices import step
from snaperz import sweep


def head(v):
    return v[0] if v else 0


def positive_run(v):
    return next((i for i, a in enumerate(v) if not a), len(v))


def drain_time(v):
    return len(v)+1-positive_run(v) if v else 0


def right(v, down):
    """Emit the number of transferred singletons and advance the right state."""
    if down:
        return 0, sweep((1,)+v)
    r = next((i for i, a in enumerate(v) if a != 1), len(v))
    return r, sweep(v[r:])


def drain_code(v):
    """Times of releases under uninterrupted zero input."""
    times = []
    t = 0
    while v:
        t += 1
        r, v = right(v, False)
        times.extend([t]*r)
    return tuple(times)


def decode(times):
    """Invert the weakly increasing release times."""
    b = len(times)
    if not b:
        return ()
    if (any(type(t) is not int or t <= 0 for t in times)
            or any(t > s for t, s in zip(times, times[1:]))
            or times[-1] > b
            or any(t <= times[-1]-b+i for i, t in enumerate(times[:-1], 1))):
        raise ValueError("invalid drain code")
    v = ()
    i = b
    for t in range(times[-1], 0, -1):
        start = i
        while i and times[i-1] == t:
            i -= 1
        v = (1,)*(start-i)+inverse_sweep(v)
    return v


def dual_release(y):
    """One inverse sweep and removal of a new head one, when present."""
    if not y:
        raise ValueError("nothing to release")
    w = inverse_sweep(y)
    if w[0] == 1:
        return True, w[1:]
    return False, w


def dual_step(u, y):
    """Step on (u, D(v)) without computing D in the update."""
    a = sweep(u)
    if a and a[-1]:
        return a[:-1], (1,)+y
    while y:
        emitted, y = dual_release(y)
        if not emitted:
            break
        a += (1,)
    return a, y


def dual_path(y):
    """Positive walk from head(y) to zero. A downstep is a release."""
    path = []
    while y:
        emitted, y = dual_release(y)
        path.append(-1 if emitted else 1)
    return tuple(path)


def unpath(h, path):
    """Reconstruct y from a positive walk, including its initial height."""
    if type(h) is not int or h < 0:
        raise ValueError("invalid starting height")
    y = ()
    for d in reversed(path):
        if d == -1:
            y = sweep((1,)+y)
        elif d == 1 and head(y) >= 2:
            y = sweep(y)
        else:
            raise ValueError("walk must be positive before the last step")
    if head(y) != h:
        raise ValueError("incorrect starting height")
    return y


def predicted_release_times(v):
    """Collapse consecutive inverse releases into a single forward tick."""
    path = dual_path(retiming_word(v))
    t = 1
    times = []
    for d in path:
        if d > 0:
            t += 1
        else:
            times.append(t)
    return tuple(times)


@dataclass(frozen=True)
class Gap:
    ticks: int
    descents: int
    corrections: tuple
    final_rise: int

    def predicted(self):
        if not self.descents:
            return 1
        return 2*self.descents + sum(h*k for h, k in self.corrections)


def short_gap(u):
    """Recognize all minimal forward gaps and return their endpoint and time."""
    k = 0
    while True:
        u = sweep(u)
        if not u or u[-1] == 0:
            break
        k += 1
        u = u[:-1]
    if not k:
        return u, 1
    for _ in range(k-1):
        u = sweep(u)
        if u and u[-1]:
            return None
    return u+(1,)*k, 2*k


def next_gap(u):
    """Start from u || 1 and compute the next terminal gap with both clocks."""
    v = ()
    descents = ticks = 0
    corrections = Counter()
    while True:
        m = len(u)
        u, v = step(u, v)
        ticks += 1
        descents += len(u) < m
        if not v:
            return u, Gap(ticks, descents, tuple(sorted(corrections.items())),
                          len(u)-m)
        if len(u) > m:
            corrections[head(v)] += 1


def gaps(n):
    if type(n) is not int or n < 1:
        raise ValueError("expected positive integer width")
    u = start = (1,)*(n-1)
    while True:
        u, gap = next_gap(u)
        yield gap
        if u == start:
            break


def audit(n):
    p = visits = exceptions = 0
    largest = None
    for gap in gaps(n):
        assert gap.predicted() == gap.ticks
        p += gap.ticks
        visits += 1
        exceptions += bool(gap.corrections)
        if not largest or gap.ticks > largest.ticks:
            largest = gap
    return p, visits, exceptions, largest


if __name__ == "__main__":
    import sys

    for arg in sys.argv[1:]:
        print(arg, *audit(int(arg)), flush=True)
