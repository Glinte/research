"""An alternating path for the terminal gap using only short moves.

A Turn represents the pre-release state z || P(A(1 || K(code))).
All tuples represent words in left-to-right order.
"""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan, retiming_word
from frontier_retention import triangle, untriangle
from prime_slices import prime
from reverse_erasure import dual
from snaperz import sweep
from terminal_release import read_runs


def rho(y):
    """The involution U A D K on any parked word."""
    return untriangle(sweep(retiming_word(triangle(y))))


def _grow(z, count):
    """Isolated A until the first terminal visit or count steps."""
    for s in range(count):
        t = sweep(z)
        if t and t[-1]:
            return z, s
        z = t
    return z, count


def _prefix(x, i):
    z, runs = read_runs(x, i)
    runs[-1] -= 1
    return z, tuple(reversed(runs[1:]))


@dataclass(frozen=True)
class Turn:
    z: tuple
    code: tuple

    @property
    def a(self):
        return self.code[0] if self.code else 0

    @property
    def state(self):
        return self.z + prime(sweep((1,) + triangle(self.code)))

    @property
    def base(self):
        return 3*len(self.code) + 2 - self.a

    def _lead(self):
        x, s = _grow(self.z, self.a+1)
        if s <= self.a:
            raise ValueError("release without an intervening attachment or birth")
        return x

    def reflect(self):
        y = self.code
        return Turn(dual(self._lead()), y[:1] + rho(y[1:]))

    def read(self):
        """Return the external label, or a Link at the first failed zero."""
        x = self._lead()
        c = self.code
        i = self.a
        for k in range(len(c)):
            x += (1,)
            if k+1 == len(c):
                break
            b = c[k+1]
            y, s = _grow(x, b)
            if s < b:
                return Link(x, i, b-s, c[k+2:], s)
            i += b-1
            x = y
        return x


@dataclass(frozen=True)
class Link:
    terminal: tuple
    i: int
    j: int
    y: tuple
    s: int

    def turn(self):
        z, prefix = _prefix(self.terminal, self.i)
        return Turn(z, prefix + (self.j+self.s,) + self.y)

    def flip(self):
        end, elapsed = _grow(self.terminal, self.s+1)
        if elapsed != self.s:
            raise ValueError("incorrect terminal return time")
        return Link(dual(end), self.j, self.i, rho(self.y), self.s)

    @property
    def discount(self):
        return 2*len(self.y) + sum(self.y) + 4


def enter(u):
    """First turn from the source u || 11."""
    return Turn(*_prefix(catalan(u) if u else (), 1))


def path(u):
    """Each yield contains a reflected turn, the exit or link, and its cost."""
    turn = enter(u)
    while True:
        other = turn.reflect()
        label = other.read()
        if not isinstance(label, Link):
            yield other, label, turn.base
            return
        yield other, label, turn.base - label.discount
        turn = label.flip().turn()


@dataclass(frozen=True)
class Edge:
    target: tuple
    ticks: int
    turns: int


def second(u):
    """T_2 E on u. Its time omits one tick of the inverse terminal gap."""
    ticks = -1
    for count, (_, endpoint, weight) in enumerate(path(u), 1):
        ticks += weight
    return Edge(endpoint, ticks, count)


def first(u):
    """E T_1 on u. A long edge uses second on a smaller label."""
    u = catalan(u) if u else ()
    y = dual(u)
    if not y or not y[-1]:
        return Edge(inverse_sweep(y), 1, 0)
    edge = second(y[:-1])
    return Edge(dual(edge.target + (1,)), edge.ticks + 1, edge.turns)


def gap(x):
    """First positive inverse terminal visit from any terminal phase."""
    x = catalan(x)
    if not x[-1]:
        raise ValueError("terminal one required")
    if len(x) == 1 or x[-2] == 0:
        return inverse_sweep(x), 1
    edge = second(x[:-2])
    return dual(edge.target + (1,)) + (1,), edge.ticks+1


@dataclass(frozen=True)
class Count:
    period: int
    visits: int
    edges: int
    turns: int

    @property
    def epsilon(self):
        return self.visits % 2

    def pulses(self, n):
        return (1 + self.epsilon)*self.period - n + 1


def packed(n):
    """Half the two-terminal-section path. Charge each fixed edge once."""
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    u = (1,) * (n-2)
    ticks = 2*n - 3
    visits = edges = turns = 0
    while True:
        for step in (first, second):
            e = step(u)
            edges += 1
            turns += e.turns
            weight = e.ticks if e.target == u else 2*e.ticks
            ticks += weight
            if step is first:
                visits += weight
            if e.target == u:
                return Count(ticks, visits, edges, turns)
            u = e.target
