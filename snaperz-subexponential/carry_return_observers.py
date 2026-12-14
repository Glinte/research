"""Simulate bounded gates with an extra finite-state observation at every gate."""

from operator import neg
from typing import NamedTuple

from carry_return_linear import first_nonzero
from carry_return_patterns import BinaryClocks, gate
from level_history import Check


class Gate(NamedTuple):
    sites: tuple
    rule: object


def unchanged(state, j, before, after):
    return state


class Key(NamedTuple):
    j: int
    i: int
    state: object
    inputs: tuple
    bit: int

    def successor(self, gates, update):
        sites, rule = gates[self.j]
        output = rule(self.inputs)
        value = output[sites.index(self.i)] if self.i in sites else self.bit
        return (self.j+1) % len(gates), self.i, update(self.state, self.j, self.inputs, output), value


class Verify(Check):
    """Compare local marginals without reconstructing the word of observer states."""

    def __init__(self, words, width, gates, update):
        super().__init__(words)
        self.width = width
        self.gates = gates
        self.update = update

    def equations(self, offers, ticks):
        w = self.w
        same, between, wrap = {}, {}, {}
        for key, x in offers.items():
            j, i, state, inputs, bit = key
            if i:
                same.setdefault((j, i, state, inputs), []).append(x)
            if i+1 < self.width:
                same.setdefault((j, i+1, state, inputs), []).append(self.image(x, neg))

            before = (j, i, state, bit)
            after = key.successor(self.gates, self.update)
            if j:
                between.setdefault(before, []).append(x)
            else:
                wrap.setdefault(before, []).append(w.slice(x, 1, ticks))
            if after[0]:
                between.setdefault(after, []).append(self.image(x, neg))
            else:
                wrap.setdefault(after, []).append(self.image(w.slice(x, 0, ticks-1), neg))
        return (same, 0), (between, 0), (wrap, 1)

    def agree(self, first, offers, ticks):
        if first != {key for key, x in offers.items() if self.w.at(x, 0)}:
            return 0
        if ticks == 1:
            return 1
        good = ticks
        for equations, delay in self.equations(offers, ticks):
            for row in equations.values():
                good = min(good, first_nonzero(self.w, row) + delay)
                if good == 1:
                    return good
        return good

    def after(self, offers, index):
        bits = [None]*self.width
        for key, x in offers.items():
            if key.j+1 == len(self.gates) and self.w.at(x, index):
                _, i, state, bits[i] = key.successor(self.gates, self.update)
        return tuple(bits), state


class Observers(BinaryClocks):
    """Each step consists of a fixed sequence of Boolean gates on named sites.

    An update(state, gate_index, inputs, outputs) returns a hashable observer
    value. Constant indegree at fixed gate and inputs gives bounded arity.
    """

    def __init__(self, gates, update=unchanged):
        self.gates = tuple(gates)
        self.update = update
        if not self.gates:
            raise ValueError('at least one gate required')

    def frame(self, configuration):
        tape, state = configuration
        row = list(tape)
        keys = set()
        for j, (sites, rule) in enumerate(self.gates):
            inputs = tuple(row[i] for i in sites)
            keys.update(Key(j, i, state, inputs, x) for i, x in enumerate(row))
            output = rule(inputs)
            state = self.update(state, j, inputs, output)
            for i, value in zip(sites, output):
                row[i] = value
        return keys, (tuple(row), state)

    def return_keys(self):
        return self.initial

    def start(self, tape, state):
        self.reset()
        if not tape:
            raise ValueError('a nonempty tape is required')
        for sites, _ in self.gates:
            if len(set(sites)) != len(sites) or any(i < 0 or i >= len(tape) for i in sites):
                raise ValueError('gate sites must be distinct tape indices')
        self.verify = Verify(self.words, len(tape), self.gates, self.update)
        configuration = tuple(tape), state
        first, _ = self.frame(configuration)
        self.initial = {k for k in first if not k.j}
        return configuration

    def trace(self, tape, ticks, state=0):
        """Generate exactly ticks frames, returning the final configuration."""
        return self.advance(self.start(tape, state), 0, ticks)

    def first_return(self, tape, state=0):
        """Requires the starting *pair* of tape and state to be periodic."""
        return self.discover(self.start(tape, state))

    def bit(self, t, i):
        """Read a bit of the tape before step t of the generated trace."""
        for key, history in self.histories.items():
            if key.j == 0 and key.i == i and self.words.at(history.data, t):
                return key.bit
        raise IndexError('missing tape site')


def fredkin(bits):
    row = list(bits)
    gate(row, 0)
    return tuple(row)


class Weighted(Observers):
    """Fredkin sweep with any integral linear summary of the instantaneous tape."""

    def __init__(self, weights, modulus=None):
        self.weights = tuple(weights)
        if modulus is not None and (type(modulus) is not int or modulus < 1):
            raise ValueError('use a positive modulus')
        self.modulus = modulus
        if len(self.weights) == 2:
            super().__init__([Gate((0,), tuple)])
            return
        gates = (Gate((j, j+1, j+2), fredkin) for j in range(len(self.weights)-2))
        super().__init__(gates, self.move)

    def reduce(self, value):
        return value % self.modulus if self.modulus else value

    def move(self, state, j, inputs, output):
        change = (output[1]-inputs[1])*(self.weights[j+1]-self.weights[j+2])
        return self.reduce(state+change)

    def packed(self):
        length = len(self.weights)
        if length % 2:
            raise ValueError('use two weights per unit of width')
        n = length//2
        p = self.first_return((1,)*n+(0,)*n, self.reduce(sum(self.weights[:n])))
        epsilon = 0 if p % 2 else self.bit(p//2, length-2)
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
