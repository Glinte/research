"""Partial products across adjacent balanced cuts, with positive-time counts."""

from dataclasses import dataclass

from controlled_peak import positions
from mass_prefix import project
from snaperz import states, sweep


def split(x, m):
    """Return both overlapping Catalan states, or None outside the two cuts."""
    x = tuple(x)
    positions(x)
    if type(m) is not int or not 1 <= m < len(x):
        raise ValueError("the retained mass must define a proper cut")
    u = project(x, m)
    if sum(x[:m]) > m and not u[-1]:
        return None
    return u, (x[m-1] + 1 - u[-1],) + x[m:]


def join(u, y):
    """Inverse of split on its allowed pairs."""
    u, y = tuple(u), tuple(y)
    positions(u)
    positions(y)
    if len(y) < 2 or (not u[-1] and y[0] != 1):
        raise ValueError("incompatible pair")
    return u[:-1] + (u[-1] + y[0] - 1,) + y[1:]


def right_step(y, bit):
    """Use the next lower terminal bit. None means loss of both contacts."""
    if bit == 1:
        return sweep(y)
    if bit != 0:
        raise ValueError("expected a bit")
    if y[0] == 1:
        return (1,) + sweep(y[1:])
    return None


def contacts(y):
    """A bit at each balanced prefix length, including the endpoints."""
    bits = 1
    surplus = 0
    for i, a in enumerate(y, 1):
        surplus += a - 1
        if not surplus:
            bits |= 1 << i
    return bits


@dataclass(frozen=True)
class Output:
    # First rejected letter, if any, is at accepted+1. Its sweep is excluded.
    state: tuple
    accepted: int
    terminal: int
    seen: int


@dataclass(frozen=True)
class TailMap:
    """A table on one short right block, indexed by its entire Catalan state."""

    width: int
    length: int
    table: dict

    @classmethod
    def letter(cls, width, bit):
        if type(width) is not int or width < 2:
            raise ValueError("expected width at least two")
        rows = {}
        for y in states(width):
            z = right_step(y, bit)
            if z is None:
                rows[y] = Output(y, 0, 0, 0)
            else:
                rows[y] = Output(z, 1, z[-1], contacts(z))
        return cls(width, 1, rows)

    def then(self, other):
        if self.width != other.width:
            raise ValueError("right widths differ")
        rows = {}
        for y, a in self.table.items():
            if a.accepted < self.length:
                rows[y] = a
            else:
                b = other.table[a.state]
                rows[y] = Output(b.state, a.accepted + b.accepted,
                                 a.terminal + b.terminal, a.seen | b.seen)
        return TailMap(self.width, self.length + other.length, rows)

    def power(self, copies):
        if type(copies) is not int or copies < 0:
            raise ValueError("expected a nonnegative repetition count")
        result = TailMap(self.width, 0, {y: Output(y, 0, 0, 0) for y in self.table})
        base = self
        while copies:
            if copies & 1:
                result = result.then(base)
            copies >>= 1
            if copies:
                base = base.then(base)
        return result

    def cycles(self):
        """Cycles of the surviving partial injection, one tuple per cycle."""
        if not self.length:
            raise ValueError("expected a positive driver period")
        visited = set()
        for start in self.table:
            path = []
            y = start
            while y not in visited:
                visited.add(y)
                path.append(y)
                a = self.table[y]
                if a.accepted < self.length:
                    break
                y = a.state
                if y == start:
                    yield tuple(path)
                    break
