"""Finite conjugacy after a sharp delay between a triangular update and singleton insertion."""

from arithmetic_return_family import inverse_sweep
from queue_cycles import drive
from reverse_erasure import reverse_step


def insert(x):
    return inverse_sweep(x+(1,))


def project(x):
    """Fold the first two cells, reducing width by one."""
    return (x[0]+x[1]-1,)+x[2:]


def shift(x):
    """Apply one shifted inverse update at fixed width."""
    return project(insert(x))


def triangular(w):
    """Same map on reversed prefix heights, including the first zero."""
    y = [0]
    for j in range(1, len(w)):
        a, b = w[j], w[j-1]
        if j >= 2 and b == w[j-2]+1:
            y.append(min(a, b))
        else:
            y.append(b+1-(a == b+1))
    return tuple(y)


def read(x):
    """Projection to the reverse erasure bits, one less than the width."""
    bits = []
    for _ in range(len(x)-1):
        bits.append(x[-1])
        x = reverse_step(x)
    return tuple(bits)


def code(bits):
    z = ()
    for b in bits:
        z = (1,)+z if b else insert(z)
    return z


def lift(bits):
    """Map t arbitrary bits back to width t+1 with delay t-1."""
    if not bits:
        return (1,)
    p = sum(bits)
    if not p:
        return (2, 0)+code(bits[:-1])
    z = code(bits)
    for _ in range(p-1):
        z = insert(z)[1:]
    return (len(bits)+1-sum(z),)+z


def singleton(bits):
    return drive((1,), bits)


def powers(bits, steps):
    """P^steps at binary time by a triangular simulation, including its transient."""
    if steps < 0:
        raise ValueError('negative steps')
    if not bits:
        return ()
    if steps < len(bits)-1:
        for _ in range(steps):
            bits = singleton(bits)
        return bits
    steps -= len(bits)-1
    x = lift(bits)
    seen = {}
    while steps:
        if x in seen:
            steps %= seen[x]-steps
            for _ in range(steps):
                x = shift(x)
            break
        seen[x] = steps
        x = shift(x)
        steps -= 1
    return read(x)
