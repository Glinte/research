"""Count widths 50 and 69 together, reusing two long intervals.

Short offsets are part of the certificate. No period, terminal gap length,
longer-width checkpoint or precomputed state is read from disk.
"""

from collections import Counter

from reflection_bridge import contact_reflection_diagonal
from resume_layers import resume
from snaperz import sweep


def require(condition):
    if not condition:
        raise ValueError("the proposed checkpoint certificate failed")


class Calculation:
    def __init__(self):
        self.work = Counter()
        self.periods = []

    def step(self, x):
        self.work["ordinary_sweeps"] += 1
        self.work["ordinary_gates"] += len(x)-1
        return sweep(x)

    def advance(self, x, t):
        for _ in range(t):
            x = self.step(x)
        return x

    def reflect(self, x):
        return contact_reflection_diagonal(x, self.work)

    def power(self, x, t, quiet=False):
        """Short-cycle construction, including validation of a terminal promise."""
        require(t >= 0)
        orbit = [x]
        for j in range(1, 10001):
            y = self.step(orbit[-1])
            if quiet:
                require(y[-1] == 0)
            if y == x:
                self.periods.append((len(x), j))
                return orbit[t % j]
            orbit.append(y)
        raise ValueError("short cycle budget exhausted")

    def search(self, x, time, tail=1):
        # time from O, phase from R. Maximum rank offset for this order.
        n = len(x)
        self.work["retime_sweeps"] += (n-1)//2
        hit = resume(x, time+n-1, tail=tail, limit=500000)
        require(hit is not None)
        self.work["binary_layers"] += hit.scanned
        return hit

    def finish(self, x, limit):
        for t in range(1, limit+1):
            x = self.step(x)
            if x[-1]:
                x = x[:-1]
            if not x:
                return t
        raise ValueError("short erasure budget exhausted")


def count():
    c = Calculation()
    # Read the dissipating 64-cell prefix, with the extra 5 cells from width 69.
    s = 1890
    x = c.advance((1,)*50, s)
    y, z = (1,)*64, (1,)*5
    for _ in range(s):
        y = c.step(y)
        b = y[-1]
        if b:
            y = y[:-1]
        z = c.step((1,)*b+z)
    require((len(y), len(z)) == (56, 13))
    r = y[:42]
    require(x[:42] == r and sum(r) == 42 and not r[-1])

    # The first common factor. Save the input to its first active boundary.
    u = r
    for q in range(1, 100001):
        v = c.step(u)
        if v[-1]:
            break
        u = v
    else:
        raise ValueError("42-cell first-event budget exhausted")
    x = u+c.power(x[42:], q-1)
    y = u+c.power(y[42:], q-1, quiet=True)
    for _ in range(28):
        before, x = x, c.step(x)
        y = c.step(y)
        require(not y[-1])
    a = s+q-1+28
    require(before[-1] == 1 and x[-1] == 0 and x[:-1] == y[:49])

    # A two-cell absence after a proves the 49-cell product interval.
    hit = c.search(x, a, tail=2)
    small = hit.result(50)
    require(hit.first_tail_hit is None)
    b = small["period"]-98-a-1
    require(b > a)
    reflected = c.reflect(c.step(x))
    last = c.step(reflected)
    target = c.step(last)
    require(not last[-1] and target[-1] == 1)
    y = reflected[:49]+c.power(y[49:], b-a, quiet=True)

    # The 56-cell eroder stays intact. The first 42 cells at the new
    # cut are a short forward shift of the reflection of u.
    for _ in range(139):
        y = c.step(y)
        require(not y[-1])
    d = b+139
    require(y[:42] == c.advance(c.reflect(u), 102))
    z = c.power(z, d-s)
    h = q-1-102
    require(h > 0)

    # The earlier 42-cell run is now traversed in reverse by reflection.
    # Only the small right factors have to be evaluated anew.
    head = c.reflect(r)
    tail = c.power(y[42:]+z, h)
    w = d+h
    large = c.search(head+tail, w)
    answer = large.result(69)

    # Recover the related erasure clock in the same pass.
    require(c.finish(y[42:], min(h, 5000)) <= h)
    erasure = w+c.finish(head, 5000)
    return dict(width50=small, width69=answer, erasure64=erasure,
                common42=(s, s+q-1), common49=(a, b),
                reflected42=(d, w), terminal_gap=b+2-(a-1),
                terminal_target=target, restart69=head+tail,
                scans=(hit.scanned, large.scanned), cycles=c.periods,
                work=dict(c.work))


if __name__ == "__main__":
    import json
    print(json.dumps(count(), indent=2))
