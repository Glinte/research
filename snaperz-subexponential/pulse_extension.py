"""One marked extension per 2-Dyck state and the first return to these extensions."""

from dataclasses import dataclass

from tilted_columns import advance, mark


def marked(x):
    return mark(sum(1 << i for i in x), len(x))


def sites(y):
    return tuple(i for i, a in enumerate(y) if a == 2)


def step(x):
    return sites(advance(marked(x)))


def threshold(x):
    return len(marked(x))+1


def section(x):
    return x+(threshold(x),)


def close(x):
    """Raise the last particle to the threshold of the shorter prefix, if below."""
    if len(x) == 1:
        return x
    return x[:-1]+(max(x[-1], threshold(x[:-1])),)


def split(x):
    """Project the first output from the marked extension to the parent size."""
    return step(close(x))


def lift(x, r):
    """Advance the child with last site r using the parent transition."""
    h = threshold(x)
    if r == h:
        return split(x)+(x[-1]+1,)
    return step(x)+(r+(r < h),)


@dataclass(frozen=True)
class Return:
    endpoint: tuple
    steps: int
    terminals: int
    level: int
    wait: int


def first_return(x):
    """Induced return on section(x), counting terminals on (start, end]."""
    m = len(x)
    y = marked(split(x))
    p = max(i for i, a in enumerate(y) if a == 2)
    bottom = p == x[-1]
    b = 0
    if bottom:
        # Run through the first peak, then ask for the next visit to it.
        while True:
            z = advance(y)
            q = max(i for i, a in enumerate(z) if a == 2)
            if q <= p:
                break
            b += 1
            y, p = z, q
        h = p
        y, p = z, q
        w = 1
    else:
        h = x[-1]-1
        w = 0
    while p < h:
        y = advance(y)
        p = max(i for i, a in enumerate(y) if a == 2)
        w += 1
    assert p == h
    return Return(sites(advance(y)), b+w+2,
                  w if bottom and h == 3*m-3 else 0, h, w)


def count(n):
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    if n == 2:
        return dict(period=2, epsilon=1, pulses=3)
    x = root = tuple(range(n//2-1))
    elapsed = terminals = 0
    while True:
        r = first_return(x)
        elapsed += r.steps
        terminals += r.terminals
        x = r.endpoint
        if x == root:
            break
    p, e = 2*elapsed, terminals % 2
    return dict(period=p, epsilon=e, pulses=p*(1+e)-n+1)
