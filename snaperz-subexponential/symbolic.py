"""Exact marked-interval doubling; BDD size is the experimental unknown.

No orbit enumeration is used to build or query the symbolic counter.
The independent reference counter is used only by tests/benchmarks.
"""

import argparse
import json
import time
from functools import lru_cache

from snaperz import catalan_number, height, sweep


class SymbolicCounter:
    def __init__(self, n, order="coordinate", backend="autoref", reordering=False,
                 mask_early=False):
        if n < 1:
            raise ValueError("length must be positive")
        if backend == "cudd":
            from dd.cudd import BDD
        else:
            from dd.autoref import BDD
        self.n = n
        self.width = n.bit_length()
        self.bdd = BDD()
        self.bdd.configure(reordering=reordering)
        self.names = [[f"a{i}b{j}" for j in range(self.width)] for i in range(n)]
        if order == "coordinate":
            variables = [v for row in self.names for v in row]
        elif order == "reverse":
            variables = [v for row in reversed(self.names) for v in row]
        elif order == "bitplane":
            variables = [self.names[i][j] for j in range(self.width) for i in range(n)]
        else:
            raise ValueError(order)
        self.bdd.declare(*variables)
        self.flat_names = [v for row in self.names for v in row]
        self.inputs = [[self.bdd.var(v) for v in row] for row in self.names]
        self.domain = self._domain()
        self.marker = self.equal(self.inputs[0], n)
        for row in self.inputs[1:]:
            self.marker &= self.equal(row, 0)
        outputs = [[bit & self.domain for bit in row] if mask_early else row[:]
                   for row in self.inputs]
        for i in range(n - 1):
            a, b = outputs[i : i + 2]
            zero, one = self.equal(a, 0), self.equal(a, 1)
            summed = self.add(a, b)
            decremented = self.add(a, self.constant((1 << self.width) - 1))
            incremented = self.add(b, self.constant(1))
            outputs[i] = [self.bdd.ite(zero, x, self.bdd.ite(one, y, z))
                          for x, y, z in zip(a, summed, decremented)]
            outputs[i + 1] = [self.bdd.ite(zero, x, self.bdd.ite(one, self.bdd.false, z))
                              for x, z in zip(b, incremented)]
        # All invalid bit strings map to the all-zero absorbing state.
        self.powers = [[bit & self.domain for row in outputs for bit in row]]
        self.hits = [self.marker]
        self.root = (n,) + (0,) * (n - 1)

    def constant(self, value):
        return [self.bdd.true if value >> j & 1 else self.bdd.false
                for j in range(self.width)]

    def equal(self, bits, value):
        answer = self.bdd.true
        for j, bit in enumerate(bits):
            answer &= bit if value >> j & 1 else ~bit
        return answer

    def add(self, a, b):
        carry = self.bdd.false
        result = []
        for x, y in zip(a, b):
            parity = self.bdd.apply("xor", x, y)
            result.append(self.bdd.apply("xor", parity, carry))
            carry = (x & y) | (parity & carry)
        return result

    def _domain(self):
        @lru_cache(None)
        def suffix(i, total):
            if i == self.n:
                return self.bdd.true if total == self.n else self.bdd.false
            answer = self.bdd.false
            for value in range(max(0, i + 1 - total), self.n - total + 1):
                answer |= self.equal(self.inputs[i], value) & suffix(i + 1, total + value)
            return answer

        result = suffix(0, 0)
        suffix.cache_clear()
        # Break the recursive closure's cycle so its manager is not finalized
        # by cyclic GC before the Function wrappers release their references.
        suffix = None
        return result

    def assignment(self, state):
        return {v: bool(a >> j & 1)
                for a, row in zip(state, self.names) for j, v in enumerate(row)}

    def evaluate(self, f, state):
        return self.bdd.let(self.assignment(state), f) == self.bdd.true

    def jump(self, k, state):
        assignment = self.assignment(state)
        bits = [self.bdd.let(assignment, f) == self.bdd.true for f in self.powers[k]]
        return tuple(sum(int(bits[i * self.width + j]) << j for j in range(self.width))
                     for i in range(self.n))

    def double(self):
        power, hit = self.powers[-1], self.hits[-1]
        substitution = dict(zip(self.flat_names, power))
        # Simultaneous substitution: P( F(x) ), not sequential assignment.
        new_hit = hit | self.bdd.let(substitution, hit)
        new_power = [self.bdd.let(substitution, f) for f in power]
        self.hits.append(new_hit)
        self.powers.append(new_power)

    def metrics(self):
        if hasattr(self.bdd, "collect_garbage"):
            self.bdd.collect_garbage()
        k = len(self.powers) - 1
        # Sum of per-root sizes is an upper bound, not shared-node count.
        return {"k": k, "span": 1 << k, "manager_nodes": len(self.bdd),
                "power_dag_sum": sum(f.dag_size for f in self.powers[k]),
                "hit_nodes": self.hits[k].dag_size}

    def count(self, observe=None):
        start = sweep(self.root)
        limit = (catalan_number(self.n) - 1).bit_length()
        while True:
            if observe:
                observe(self.metrics())
            k = len(self.hits) - 1
            if self.evaluate(self.hits[k], start):
                break
            if k >= limit:
                raise AssertionError("Catalan period bound violated")
            self.double()
        elapsed, state = 0, start
        for j in reversed(range(k)):
            if not self.evaluate(self.hits[j], state):
                state = self.jump(j, state)
                elapsed += 1 << j
        assert state == self.root
        period = elapsed + 1
        midpoint, exponent = self.root, period // 2
        if period % 2 == 0:
            for j in range(exponent.bit_length()):
                if exponent >> j & 1:
                    midpoint = self.jump(j, midpoint)
        epsilon = int(period % 2 == 0 and height(midpoint) == 1)
        return {"period": period, "epsilon": epsilon,
                "pulses": (1 + epsilon) * period - self.n + 1}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--order", choices=["coordinate", "reverse", "bitplane"], default="coordinate")
    parser.add_argument("--backend", choices=["autoref", "cudd"], default="autoref")
    parser.add_argument("--reordering", action="store_true")
    parser.add_argument("--mask-early", action="store_true")
    args = parser.parse_args()
    start = time.perf_counter()
    counter = SymbolicCounter(args.n, args.order, args.backend, args.reordering, args.mask_early)

    def observe(row):
        print(json.dumps({**row, "seconds": time.perf_counter() - start}), flush=True)

    result = counter.count(observe)
    print(json.dumps({**result, "seconds": time.perf_counter() - start}), flush=True)


if __name__ == "__main__":
    main()
