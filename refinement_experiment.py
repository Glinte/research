"""Refine invariant candidate domains with synthesized finite-memory features.

This starts from the full Catalan domain, not an enumerated canonical orbit.
It can stall, and no subexponential complexity bound is claimed.
"""

import argparse
import json
import time
from math import lcm

from distance_certificate import save
from snaperz import height
from template_synthesis import Template, catalan_domain, first_state, select_value


def combined_invariant(system, n):
    """Encode all invariant values in one exact mixed-radix integer.

    A path has n edges. If an integral basis vector has maximum edge magnitude
    M, its path values fit in an interval of length 2*n*M. Radix larger than
    this range makes equality of the combined value equivalent to equality
    of every basis invariant, without enumerating the domain.
    """
    weights = [0] * system.variables
    multiplier = 1
    count = 0
    for j in range(system.variables):
        if j in system.pivots:
            continue
        vector = system.solution({j: 1}, homogeneous=True)
        scale = lcm(*(value.denominator for value in vector))
        integers = [int(value * scale) for value in vector]
        for i, value in enumerate(integers):
            weights[i] += multiplier * value
        multiplier *= 2 * n * max(abs(value) for value in integers) + 1
        count += 1
    return weights, count


def refine(n, memory, max_rounds=20, output=None):
    diagram, domain = catalan_domain(n)
    root = (n,) + (0,) * (n - 1)
    for iteration in range(max_rounds):
        start = time.perf_counter()
        metrics = diagram.stats(domain)
        template = Template(diagram, domain, memory=memory)
        invariants, stats = template.equations()
        free = next((j for j in range(template.variables) if j not in invariants.pivots), None)
        print(json.dumps({"stage": "invariants", "iteration": iteration, "memory": memory,
                          "domain": metrics, "template_nodes": len(template.branches), **stats,
                          "nullity": template.variables - len(invariants.pivots),
                          "seconds": time.perf_counter() - start}), flush=True)
        if free is None:
            countdown, countdown_stats = template.equations(countdown=True)
            if countdown.inconsistent:
                print(json.dumps({"stage": "stalled", "domain_cardinality": metrics["cardinality"],
                                  "countdown": countdown_stats}), flush=True)
                return False
            expr, scale = template.instantiate(countdown.solution())
            assert scale == 1
            expr = diagram.shift(expr, -diagram.evaluate(expr, root))
            period = metrics["cardinality"]
            midpoint, work = None, 0
            if period % 2 == 0:
                chosen, work = select_value(diagram, expr, period // 2)
                assert chosen is not None and diagram.stats(chosen)["cardinality"] == 1
                midpoint = first_state(diagram, chosen)
            assert diagram.verify(expr, period, midpoint)
            if output:
                save(output, diagram, expr, period, midpoint)
            epsilon = int(midpoint is not None and height(midpoint) == 1)
            print(json.dumps({"stage": "solved", "period": period, "epsilon": epsilon,
                              "pulses": (1 + epsilon) * period - n + 1,
                              "midpoint_subproblems": work, "certificate_nodes": diagram.stats(expr)["nodes"]}),
                  flush=True)
            return True
        values, basis_count = combined_invariant(invariants, n)
        invariant, _ = template.instantiate(values)
        selected, work = select_value(diagram, invariant, diagram.evaluate(invariant, root))
        assert selected is not None
        selected_size = diagram.stats(selected)["cardinality"]
        assert 0 < selected_size < metrics["cardinality"]
        print(json.dumps({"stage": "restricted", "cardinality": selected_size,
                          "basis_count": basis_count,
                          "combined_weight_bits": max(abs(value).bit_length() for value in values),
                          "level_set_subproblems": work}), flush=True)
        domain = selected
        diagram.collect(domain)
    print(json.dumps({"stage": "iteration_limit"}), flush=True)
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--memory", type=int, default=1)
    parser.add_argument("--max-rounds", type=int, default=20)
    parser.add_argument("--output")
    args = parser.parse_args()
    refine(args.n, args.memory, args.max_rounds, args.output)


if __name__ == "__main__":
    main()
