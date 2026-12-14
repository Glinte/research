"""Solve affine equations along both directed walks of the idle-layer clock.

A feature machine reads particle gaps. Its initial vector is a dictionary
with nonnegative integer keys. For a basis state q, transitions(i, m, z, q)
yields (destination, weight) pairs on reading gap z after i gaps of total m.
All entries are integers. Four independent output vectors give the remaining
time and the scale in each direction.
"""

from collections import defaultdict
from dataclasses import dataclass
from typing import Callable

from facilitated_sweep import toggle


def _add(row, key, value, modulus):
    value = (row.get(key, 0) + value) % modulus
    if value:
        row[key] = value
    else:
        row.pop(key, None)


class Span:
    """Triangular generators over Z/2^b. Pivot on the largest coordinate."""

    def __init__(self, bits):
        if type(bits) is not int or bits < 1:
            raise ValueError("positive precision required")
        self.modulus = 1 << bits
        self.pivots = {}

    def add(self, vector):
        m = self.modulus
        row = {j: v % m for j, v in vector.items() if v % m}
        while row:
            j = max(row)
            pivot = self.pivots.get(j)
            value = row[j]
            divisor = value & -value
            if pivot is None or divisor < pivot[j]:
                unit = pow(value // divisor, -1, m)
                self.pivots[j] = {k: v*unit % m for k, v in row.items()}
                if pivot is None:
                    return
                row, pivot = pivot.copy(), self.pivots[j]
            multiplier = row[j] // pivot[j]
            for k, v in pivot.items():
                _add(row, k, -multiplier*v, m)

    def solve(self):
        """Read coordinate -1 as the right hand side. Free coordinates get zero."""
        m = self.modulus
        # A nonunit pivot imposes a divisibility condition on lower columns.
        # The new row may create pivots absent at the start of this loop.
        columns = sorted({j for row in self.pivots.values() for j in row if j >= 0})
        for j in reversed(columns):
            pivot = self.pivots.get(j)
            if pivot and pivot[j] > 1:
                self.add({k: v*(m // pivot[j]) for k, v in pivot.items()})
        if -1 in self.pivots:
            return None
        values = {-1: -1}
        for j in columns:
            row = self.pivots.get(j)
            if row:
                rhs = -sum(v*values.get(k, 0) for k, v in row.items()) % m
                assert rhs % row[j] == 0
                values[j] = rhs // row[j]
        del values[-1]
        return values


@dataclass
class Features:
    initial: dict
    transitions: Callable

    def advance(self, vector, i, mass, block, modulus):
        for gap in block:
            result = {}
            for q, coefficient in vector.items():
                for destination, weight in self.transitions(i, mass, gap, q):
                    if type(destination) is not int or destination < 0:
                        raise ValueError("expected nonnegative integer states")
                    _add(result, destination, coefficient*weight, modulus)
            vector = result
            i += 1
            mass += gap
        return vector

    def evaluate(self, gaps, modulus):
        return self.advance(self.initial, 0, 0, gaps, modulus)


def _blocks(n, i, mass, size):
    """The total gap mass through any cut is at most its rank."""
    room = i+size-mass
    for total in range(room if i+size == n else 0, room+1):
        if size == 1:
            block = (total,)
            yield block, block
        else:
            for a in range(min(total, room-1)+1):
                block = (a, total-a)
                image = list(block)
                toggle(image, 0)
                yield block, tuple(image)


def _pair(left, right):
    return {2*q+t: v for t, vector in enumerate((left, right)) for q, v in vector.items()}


def _split(row):
    return tuple({q//2: v for q, v in row.items() if q % 2 == t} for t in (0, 1))


def layer_rows(n, phase, features, bits):
    """Span of the paired feature rows, separately by activity and terminal."""
    table = {(0, False, False): Span(bits)}
    table[0, False, False].add(_pair(features.initial, features.initial))
    i = 0
    while i < n:
        size = 1 if i+1 == n or (i+n+phase) % 2 else 2
        following = defaultdict(lambda: Span(bits))
        for (mass, active, _), space in table.items():
            for block, image in _blocks(n, i, mass, size):
                group = (mass+sum(block), active or image != block,
                         i+size == n and block[-1] == 1)
                target = following[group]
                for row in space.pivots.values():
                    left, right = _split(row)
                    a = features.advance(left, i, mass, block, space.modulus)
                    b = features.advance(right, i, mass, image, space.modulus)
                    target.add(_pair(a, b))
        i += size
        table = following
    for (_, active, terminal), space in table.items():
        for row in space.pivots.values():
            yield active, terminal, *_split(row)


def _equations(phase, active, terminal, x, y):
    # Low two bits of a column select f_U, g_U, f_V, g_V.
    time = {4*j+2*phase: v for j, v in x.items()}
    scale = {4*j+2*phase+1: v for j, v in x.items()}
    if active:
        time.update({j: -2*v for j, v in scale.items()})
        time.update({4*j+2*(1-phase): -v for j, v in y.items()})
        scale.update({4*j+2*(1-phase)+1: -v for j, v in y.items()})
        yield scale
    elif phase and terminal:
        time.update({j: -v for j, v in scale.items()})
    yield time


def synthesize(n, features, bits=None):
    """Return one modular witness or None if the supplied space fails."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive width")
    bits = 2*n+1 if bits is None else bits
    space = Span(bits)
    root = features.evaluate((0,)*(n-1)+(n,), space.modulus)
    space.add({-1: 1, **{4*j+1: v for j, v in root.items()}})
    for phase in (0, 1):
        for row in layer_rows(n, phase, features, bits):
            for equation in _equations(phase, *row):
                space.add(equation)
    return space.solve()


def readout(n, features):
    """Return exact counts from the root, or None for an inadequate space."""
    witness = synthesize(n, features)
    if witness is None:
        return None
    modulus = 1 << (2*n+1)
    root = features.evaluate((0,)*(n-1)+(n,), modulus)
    value = sum(v*witness.get(4*j, 0) for j, v in root.items()) % modulus
    period, epsilon = value // 2 + 1, value % 2
    return dict(period=period, epsilon=epsilon, pulses=(1+epsilon)*period-n+1)
