"""Polynomial bit-cost periods of a cyclic capacity-one carrier.

A state is (carrier, x_0,...,x_{q-1}) with a bit and q nonnegative
unbounded boxes. Drop one if carrying, otherwise pick up one if possible.
Put the updated box last. See frontier-carrier.md for the elimination proof.
"""

from collections import Counter
from dataclasses import dataclass
from math import gcd


def tick(state):
    c, x = state[:2]
    d = int(c == 0 and x > 0)
    return (d,) + state[2:] + (x+c-d,)


def normalized(w):
    return len(w) % 2 == 0 or 0 in w[::2]


def reduce_minimum(w):
    """The even-box idle return has a removable number of whole turns."""
    t = min(w[::2]) if len(w) % 2 else 0
    return tuple(x-t*int(i % 2 == 0) for i, x in enumerate(w)), t


def idle_passage(w):
    """Reference one-step induction from the idle state (0,0)+w."""
    if not normalized(w):
        raise ValueError("normalize first")
    pivot = next((i for i in range(0, len(w), 2) if w[i] == 0), len(w))
    suffix = (w+(0,))[pivot+1:]
    prefix = tuple(x+2*(i % 2)-1 for i, x in enumerate(w[:pivot]))
    return suffix+prefix, pivot+1, sum(w[:pivot])


@dataclass(frozen=True)
class Layer:
    size: int
    modulus: int
    positions: tuple

    def order(self, shift):
        """Order of translating the position multiset modulo the vacancy."""
        p = self.modulus
        k = p//gcd(p, shift)
        values = Counter(self.positions)
        # A nontrivial translation has equal-sized cycles on the circle.
        # Its order, when it preserves this multiset, divides the number of marks.
        for divisor in range(gcd(k, len(self.positions)), 0, -1):
            if k % divisor or len(self.positions) % divisor:
                continue
            delta = shift*(k//divisor)
            if all(values[(x+delta) % p] == multiplicity for x, multiplicity in values.items()):
                return k//divisor
        raise AssertionError("identity shift did not work")


def delete_layer(w):
    """Delete every pair attaining the current maximal adjacent sum."""
    if not normalized(w) or not any(w):
        raise ValueError("nonzero normalized word required")
    a = max(x+y for x, y in zip(w, w[1:]))
    p = 1+(len(w)+1)*a-2*sum(w)
    marks = []
    while True:
        j = next((i for i in range(len(w)-1) if w[i]+w[i+1] == a), None)
        if j is None:
            break
        position = j*a+w[j+1]-2*sum(w[:j])
        if not 0 <= position < p or (marks and position < marks[-1]):
            raise AssertionError("invalid mark ordering")
        marks.append(position)
        w = w[:j]+w[j+2:]
    if not normalized(w):
        raise AssertionError("elimination broke normalization")
    return w, Layer(a, p, tuple(marks))


def restore_layer(w, layer):
    """Inverse to delete_layer, also useful for checking the marks."""
    a = layer.size
    for mark in reversed(layer.positions):
        left = total = 0
        for j, right in enumerate(w+(0,)):
            v = mark-j*a+2*total
            if left <= v <= a-right:
                w = w[:j]+(a-v, v)+w[j:]
                break
            left, total = right, total+right
        else:
            raise ValueError("invalid mark")
    return w


@dataclass(frozen=True)
class Lap:
    length: int
    idles: int

    @property
    def pickups(self):
        return (self.length-self.idles)//2


def idle_lap(w):
    """The orbit period starting from (0,0)+w, by sums over shorter laps."""
    q = len(w)+1
    w, t = reduce_minimum(w)
    layers = []
    while any(w):
        w, layer = delete_layer(w)
        layers.append(layer)
    length = idles = 1
    moved_mass = 0
    for layer in reversed(layers):
        a = layer.size
        shift = a*length-2*moved_mass
        repeat = layer.order(shift)
        wraps, rem = divmod(len(layer.positions)*repeat*shift, layer.modulus)
        if rem or shift <= 0:
            raise AssertionError("invalid total wrap count")
        idles *= repeat
        length = repeat*length + 2*wraps
        moved_mass = repeat*moved_mass + a*wraps
    return Lap(length + q*t*idles, idles)


def count(carrier, boxes):
    """Primitive tick period and numbers of idle ticks and pickups."""
    boxes = tuple(boxes)
    if type(carrier) is not int or carrier not in (0, 1):
        raise ValueError("carrier must be an integer bit")
    if not boxes or any(type(x) is not int or x < 0 for x in boxes):
        raise ValueError("at least one nonnegative integer box required")
    q = len(boxes)
    y = (carrier,) + boxes
    if q % 2 == 0:
        if carrier:
            y = tick(y)
        t = min(y[1::2])
        y = (0,) + tuple(x+(2*(i % 2)-1)*t for i, x in enumerate(y[1:]))
    # At even q an idle is now at most q ticks away. At odd q a run of
    # 2q nonidle ticks restores every box and the carrier.
    root = y
    for steps in range(1, 2*q+1):
        if y[:2] == (0, 0):
            return idle_lap(y[2:])
        y = tick(y)
        if y == root:
            return Lap(steps, 0)
    raise AssertionError("idle search exceeded two turns")
