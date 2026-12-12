"""Finite right walls, duplicated positions and weighted returns to a final tie."""

from dataclasses import dataclass


def sweep(w, wall, k=1):
    """F_k on positions at most wall. The wall is the final right neighbor."""
    y = [0]
    for j in range(1, len(w)):
        d = w[j]-w[j-1]
        if d > k:
            y.append(w[j])
        elif d == k or (w[j+1] if j+1 < len(w) else wall) == w[j]:
            y.append(y[-1])
        else:
            y.append(w[j]+1)
    return tuple(y)


def double(w):
    return tuple(j for a in w for j in (a, a))


def split(w, wall):
    return tuple(j for a, b in zip(w, w[1:]+(wall,)) for j in (a, a+(b > a)))


@dataclass(frozen=True)
class Visit:
    endpoint: tuple
    steps: int
    terminals: int


def touch(w, wall):
    """First positive touch of the right wall, assuming it is reached."""
    t = 0
    if w[-1] == wall:
        w = sweep(w, wall)
        t = 1
    while w[-1] < wall:
        x, r = w[:-1], w[-1]
        if x[-1] == r and r+1 < wall:
            x, v = touch(x, r)
            w = x+(r+1,)
            t += v
        elif x[-1] < r-1:
            x, v = touch(x, r-1)
            w = x+(r,)
            t += v
        w = sweep(w, wall)
        t += 1
    return w, t


def tie_return(x, wall):
    """Input and output omit the tied last particle. Count on [start, end)."""
    a = x[-1]
    if a == wall:
        return Visit(sweep(x, wall), 1, 1)
    y, v = touch(x, a)
    return Visit(sweep(y, wall), v+1, v if a+1 == wall else 0)


def lap(mass, wall):
    """Period and terminal-positive count from the packed root, mass >= 2."""
    x = root = (0,)*(mass-1)
    t = v = 0
    while True:
        r = tie_return(x, wall)
        t += r.steps
        v += r.terminals
        x = r.endpoint
        if x == root:
            return t, v


def count(n):
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1)
    p, v = lap(n, n-1)
    e = v % 2
    return dict(period=p, epsilon=e, pulses=p*(1+e)-n+1)
