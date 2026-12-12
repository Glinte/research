"""Section of terminal visits and peaks in last-prime width.

Every section point has a settled prefix z and a schedule q. Two
involutions on these data give the next point and a midpoint counter.
See cut-time-peaks.md for the domain and clock conventions.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from binary_mass_retiming import retiming_word_fast
from frontier_retention import triangle, untriangle
from reverse_erasure import dual
from snaperz import sweep


def power(x, d):
    step = inverse_sweep if d < 0 else sweep
    for _ in range(abs(d)):
        x = step(x)
    return x


def rho(q, d=1):
    """The schedule involution K^(-1) A^d D K. Literal exponent d."""
    return untriangle(power(retiming_word_fast(triangle(q)), d))


def admissible(q):
    """Nonterminal schedules have two spare final zeros and strict slack."""
    if len(q) < 2 or q[-2:] != (0, 0):
        return False
    slack = 0
    for a in reversed(q[:-2]):
        slack += 1 - a
        if slack < 1:
            return False
    return True


def gamma(q):
    """Right prime just after a descent."""
    return (len(q) - sum(q), 0) + triangle(q[:-2])


@dataclass(frozen=True)
class Event:
    """Empty schedule means a terminal state z || 1."""

    z: tuple
    q: tuple

    @property
    def t(self):
        return len(self.q) - 1 - sum(self.q) if self.q else 0

    def physical(self):
        if not self.q:
            return self.z + (1,)
        return power(self.z, -self.t) + gamma(self.q)


def section(x):
    """Encode physical Catalan x, or return None outside the section."""
    if x[-1]:
        return Event(x[:-1], ())
    k = height = 0
    for i, a in enumerate(x[:-1], 1):
        height += a - 1
        if height == 0:
            k = i
    z, w = x[:k], x[k:]
    if w[1]:
        return None
    for _ in range(w[0] - 1):
        z = sweep(z)
        if z and z[-1]:
            return None
    return Event(z, untriangle(w[2:]) + (0, 0))


def reflect(e):
    """J on the section. Physically this is A^sum(q) after reflection."""
    return Event(dual(power(e.z, -e.t)), rho(e.q))


def grow(z, q):
    """Prepend waits by reverse erasure until the prefix is quiet."""
    t = len(q) - 1 - sum(q)
    waits = []
    x = z
    while x:
        for i in range(t):
            if x[-1]:
                waits.append(i)
                t += 1 - i
                x = x[:-1]
                z = x
                break
            x = inverse_sweep(x)
        else:
            break
    return Event(z, tuple(reversed(waits)) + q)


def extend(z, q):
    """Apply a schedule over z. Return None at any invalid hold."""
    for a in q:
        z += (1,)
        for _ in range(a):
            z = sweep(z)
            if z[-1]:
                return None
    return z


def mate(e):
    """H and the positive forward clock to J H(e)."""
    z, q = e.z, e.q
    if not q:
        x = sweep(z)
        if not x or not x[-1]:
            return Event(dual(x), ()), 1
        m = grow(dual(x[:-1]), (0, 0))
        return m, len(m.q) - 1 + sum(m.q)

    elapsed = e.t
    for i, a in enumerate(q):
        z += (1,)
        for j in range(1, a + 1):
            z = sweep(z)
            elapsed += 1
            if z[-1]:
                beta = q[i + 1:]
                d = len(beta) - 2 - sum(beta) + j - a
                base = (d,) + rho(beta)
                m = grow(dual(z[:-1]), base)
                left = m.q[:len(m.q) - len(base)]
                return m, elapsed + len(left) + sum(left)
    return Event(dual(z[:-1]), ()), elapsed


def count(n):
    """Primitive period, terminal parity and pulses by the two involutions."""
    if type(n) is not int or n < 1:
        raise ValueError("positive width required")
    if n == 1:
        return dict(period=1, epsilon=0, pulses=1, edges=0)
    e = Event((), (0,) * n)
    elapsed = edges = 0
    while True:
        m, delta = mate(e)
        if m == e:
            period = 2 * elapsed + delta - sum(e.q)
            epsilon = 0
            break
        elapsed += delta
        edges += 1
        e = reflect(m)
        if e == m:
            period = 2 * elapsed - sum(m.q)
            epsilon = int(not m.q)
            break
    return dict(period=period, epsilon=epsilon,
                pulses=(1 + epsilon) * period - n + 1, edges=edges)


if __name__ == "__main__":
    import sys
    for width in sys.argv[1:]:
        print(width, count(int(width)))
