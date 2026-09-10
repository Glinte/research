"""Count the canonical orbit as a set after marked-interval saturation."""

import argparse
import json
import time

from snaperz import catalan_number, height, sweep
from symbolic import SymbolicCounter


def exact_cardinality(bdd, root, nvars):
    """Integer-only model count, including skipped levels/complemented edges.

    Avoid a floating-point backend count losing integer precision for large L.
    """
    memo = {}

    def level(f):
        return nvars if f in (bdd.true, bdd.false) else bdd.succ(f)[0]

    def visit(f):
        if f == bdd.false:
            return 0
        if f == bdd.true:
            return 1
        if f in memo:
            return memo[f]
        i, low, high = bdd.succ(f)
        if f.negated:
            low, high = ~low, ~high
        answer = ((visit(low) << (level(low) - i - 1))
                  + (visit(high) << (level(high) - i - 1)))
        memo[f] = answer
        return answer

    result = visit(root) << level(root)
    memo.clear()
    visit = None  # break the recursive closure's reference cycle
    return result


class AggregateCounter(SymbolicCounter):
    def metrics(self):
        if hasattr(self.bdd, "collect_garbage"):
            self.bdd.collect_garbage()
        k = len(self.hits) - 1
        return {"k": k, "span": 1 << k, "manager_nodes": len(self.bdd),
                "power_k": len(self.powers) - 1,
                "power_dag_sum": sum(f.dag_size for f in self.powers[-1]),
                "hit_nodes": self.hits[k].dag_size}

    def count(self, observe=None):
        start = sweep(self.root)
        limit = (catalan_number(self.n) - 1).bit_length()
        while True:
            if observe:
                observe(self.metrics())
            if self.evaluate(self.hits[-1], start):
                break
            k = len(self.hits) - 1
            if k >= limit:
                raise AssertionError("Catalan period bound violated")
            substitution = dict(zip(self.flat_names, self.powers[-1]))
            hit = self.hits[-1]
            self.hits.append(hit | self.bdd.let(substitution, hit))
            # Once the whole cycle is covered, the final global power is unused.
            # Prior powers suffice for the midpoint exponent <= 2**k.
            if not self.evaluate(self.hits[-1], start):
                self.powers.append([self.bdd.let(substitution, f) for f in self.powers[-1]])
        period = exact_cardinality(self.bdd, self.hits[-1], len(self.flat_names))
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
    counter = AggregateCounter(args.n, args.order, args.backend, args.reordering, args.mask_early)

    def observe(row):
        print(json.dumps({**row, "seconds": time.perf_counter() - start}), flush=True)

    result = counter.count(observe)
    print(json.dumps({**result, "seconds": time.perf_counter() - start}), flush=True)


if __name__ == "__main__":
    main()
