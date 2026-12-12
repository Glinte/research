"""A second exact clock test for terminal targets u || 1^L.

The short-tail test is quadratic in the physical width. For a fixed
erodible u the work stabilizes, independently of L. See tail-clock.md.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep


def append_inverse(x):
    return inverse_sweep(x+(1,))


def run(x):
    return next((i for i, a in enumerate(reversed(x)) if a != 1), len(x))


def remaining(v):
    """Minimum ticks until the terminal one from x || P(v)."""
    return 2*len(v)-v[0] if v else 0


def inverse_cut(x, v):
    """Previous prime factors and correction to the minimum wait."""
    if not v:
        raise ValueError("use a nonterminal state")
    w = inverse_sweep(v)
    if w[0] == 1:
        return append_inverse(x), w[1:], 0
    count = run(x)
    return (inverse_sweep(x[:len(x)-count]), (1,)*count+w,
            2*count+v[0] if count else 0)


@dataclass(frozen=True)
class Collapse:
    active: tuple
    gaps: tuple
    time: int

    def right(self):
        return tuple(1+gap for gap in self.gaps)+(0,)*sum(self.gaps)

    def state(self):
        """The explicit state at time L-1, for small checks."""
        g = self.time+1-sum(self.gaps)
        return self.active+(g,)+self.right()+(0,)*(g-1)


def collapse(u, length):
    """Pop all trailing ones before each paid step, including step L-1."""
    if type(length) is not int or length < 2:
        raise ValueError("at least two trailing ones required")
    x = tuple(u)
    waits = []
    time = last = 0
    while x and time < length-1:
        while x and x[-1]:
            waits.append(time-last)
            x = x[:-1]
            last = time
        x = inverse_sweep(x)
        time += 1
    return Collapse(x, tuple(reversed(waits)), length-1)


def actions(b):
    """The first 2*len(b) drain steps for the finite balanced word b."""
    while b:
        if b[0]:
            yield False
            w = inverse_sweep(b)
            b = (w[0]-1,)+w[1:]
        else:
            yield True
            b = inverse_sweep(b[1:])


@dataclass(frozen=True)
class Test:
    base: int
    penalty: int
    width: int
    prefix: tuple
    advances: int

    @property
    def exact(self):
        return self.penalty == 0

    @property
    def lower(self):
        return self.base+self.penalty

    def endpoint(self):
        """Recover the previous terminal visit when the test succeeds."""
        if not self.exact:
            raise ValueError("further waiting time unresolved")
        x = self.prefix
        for _ in range(self.advances):
            x = append_inverse(x)
        return x+(1,)


def evaluate(u, length):
    """Exact clock, or a certified strictly larger lower bound."""
    z = collapse(u, length)
    x = z.active
    s = sum(z.gaps)
    b = z.right()
    h = length-s-1
    base = 2*(len(z.gaps)+length-1)+s
    for advance in actions(b):
        if advance:
            x = append_inverse(x)
            h -= 1
        elif x and x[-1]:
            return Test(base, h+2*run(x), len(b), x, h)
        else:
            x = inverse_sweep(x)
            h += 1
    return Test(base, 0, len(b), x, h)


@dataclass(frozen=True)
class Family:
    """Certificate for a fixed erodible prefix and all long enough tails."""
    m: int
    s: int
    cross: tuple
    surplus: int
    first: int | None
    penalty: int

    @property
    def threshold(self):
        return self.s+2

    def lower(self, length):
        if length < self.threshold:
            raise ValueError("use the finite test for this length")
        if not self.surplus:
            return 2*(self.m+length-1)+self.s
        return 3*length+2*self.m-1+self.penalty


def long_family(u, limit):
    """None when reverse erasure needs more than the supplied sweeps."""
    if type(limit) is not int or limit < 0:
        raise ValueError("nonnegative clock limit required")
    z = collapse(u, limit+2)
    if z.active:
        return None
    x = ()
    first = None
    d = penalty = 0
    drift = 0
    for t, advance in enumerate(actions(z.right())):
        if advance:
            drift -= 1
            x = append_inverse(x)
        elif x and x[-1]:
            if first is None:
                first = t
                penalty = drift+2*run(x)-2
            drift += 1
            x = inverse_sweep(x[:-1]+(x[-1]+1,))
            d += 1
        else:
            drift += 1
            x = inverse_sweep(x)
    assert drift == 0
    assert sum(x) == len(x)+d
    return Family(len(u), sum(z.gaps), x, d, first, penalty)


def audit(n):
    """Compare every claimed gap with independent inverse replay for O_n."""
    x = start = (1,)*n
    t = 0
    counts = dict(single=0, minimum=0, further=0, unresolved=0)
    lengths = dict.fromkeys(counts, 0)
    while True:
        l = run(x)
        if l == 1:
            name = 'single'
            test = None
        else:
            test = evaluate(x[:-l], l)
            if test.exact:
                name = 'minimum' if test.base == 2*l-2 else 'further'
            else:
                name = 'unresolved'
        prev = t
        while True:
            x = inverse_sweep(x)
            t += 1
            if x[-1]:
                break
        counts[name] += 1
        lengths[name] += t-prev
        if test is None:
            assert t-prev == 1
        elif test.exact:
            assert t-prev == test.base and x == test.endpoint()
        else:
            assert t-prev >= test.lower > test.base
        if x == start:
            return t, counts, lengths


if __name__ == '__main__':
    import sys
    for width in sys.argv[1:]:
        print(width, *audit(int(width)))
