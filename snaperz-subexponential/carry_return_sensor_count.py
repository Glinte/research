"""Automatic learning of projected Fredkin wire histories."""

from collections import defaultdict
from itertools import combinations
from math import comb
from operator import neg

from carry_return_linear import first_nonzero
from carry_return_patterns import BinaryClocks
from carry_return_sensors import Relations, gate_bags, read, unroll, wire_count
from level_history import Check


def candidates(n, budget):
    """The direct gate cover and all small sets up to a total of budget."""
    count = wire_count(n)
    bags = {tuple(sorted(b)) for b in gate_bags(n)}
    for k in range(1, count+1):
        need = comb(count, k)
        if need > budget:
            break
        budget -= need
        bags.update(combinations(range(count), k))
    return sorted(bags)


class Verify(Check):
    def __init__(self, words, relations, edges):
        super().__init__(words)
        self.relations = relations
        self.edges = edges

    def equations(self, offers, ticks):
        w = self.w
        records = defaultdict(list)
        for (i, label), x in offers.items():
            records[i].append((label, x))
        for e in self.edges:
            rows = defaultdict(list)
            for label, x in records[e.i]:
                old = w.slice(x, 0, ticks-1) if e.delay else x
                rows[e.left[label]].append(self.image(old, neg))
            for label, x in records[e.j]:
                new = w.slice(x, 1, ticks) if e.delay else x
                rows[e.right[label]].append(new)
            for row in rows.values():
                yield row, int(e.delay)

    def agree(self, first, offers, ticks):
        if {key for key, x in offers.items() if self.w.at(x, 0)} != first:
            return 0
        if ticks == 1:
            return 1
        good = ticks
        for row, delay in self.equations(offers, ticks):
            good = min(good, first_nonzero(self.w, row) + delay)
            if good == 1:
                return good
        return good

    def before(self, offers, index):
        tape = [None]*(2*self.relations.n)
        for (i, label), x in offers.items():
            if self.w.at(x, index):
                for b, wire in enumerate(self.relations.bags[i]):
                    if wire < len(tape):
                        tape[wire] = (label >> b) & 1
        assert None not in tape
        return tuple(tape)

    def after(self, offers, index):
        return unroll(self.before(offers, index))[1]


class Restart(Exception):
    pass


class Sensors(BinaryClocks):
    """Use a supplied family or search all sets of incrementally larger size."""

    def __init__(self, initial_budget=128, cap=8):
        if any(type(x) is not int or x < 1 for x in (initial_budget, cap)):
            raise ValueError('use positive budgets and projection caps')
        self.initial_budget = initial_budget
        self.cap = cap

    def frame(self, tape):
        wires, after = unroll(tape)
        labels = {(i, read(wires, self.relations.bags[i])) for i in self.live}
        return labels, after

    def return_keys(self):
        return self.initial

    def put(self, first, ticks):
        super().put(first, ticks)
        fresh = False
        for i, label in first:
            if label not in self.observed[i]:
                fresh = True
                self.observed[i].add(label)
        over = {i for (i, _), h in self.histories.items()
                if len(h.anchor) > self.budget or len(self.observed[i]) > self.budget}
        if over:
            self.allowed.difference_update(over)
            raise Restart
        if fresh:
            result = self.relations.solve(self.live, self.observed, self.cap)
            if result is None or result[0] != self.live:
                self.prunings += 1
                raise Restart
            self.verify.edges = result[1]

    def attempt(self, tape):
        r = self.relations
        self.allowed = set(r.values)
        self.observed = {i: set() for i in r.values}
        while True:
            result = r.solve(self.allowed, self.observed, self.cap)
            if result is None:
                if r.solve(r.values, self.observed, self.cap) is None:
                    raise ValueError('no certified cover in this family at the supplied cap')
                return None
            self.live, edges = result
            self.attempts += 1
            self.reset()
            self.initial, _ = self.frame(tape)
            self.verify = Verify(self.words, r, edges)
            try:
                return self.discover(tape)
            except Restart:
                pass

    def packed(self, n, bags=None):
        """For bags=None include the basic gate cover and search all small sets."""
        if type(n) is not int or n < 1:
            raise ValueError('positive width required')
        self.attempts = self.doublings = self.prunings = 0
        if n == 1:
            return dict(period=1, epsilon=0, pulses=1)
        if bags is None and self.cap < 8:
            raise ValueError('automatic search uses cap at least eight for the gate cover')
        tape = (1,)*n+(0,)*n
        self.budget = self.initial_budget
        if bags is not None:
            self.relations = Relations(n, bags)
        while True:
            if bags is None:
                self.relations = Relations(n, candidates(n, self.budget))
            p = self.attempt(tape)
            if p is not None:
                break
            self.budget *= 2
            self.doublings += 1
        epsilon = 0
        if p % 2 == 0:
            data = {k: h.data for k, h in self.histories.items()}
            epsilon = self.verify.before(data, p//2)[-2]
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
