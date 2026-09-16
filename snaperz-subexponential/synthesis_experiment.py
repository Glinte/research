"""Measure exact invariant and countdown synthesis from unlabelled domains."""

import argparse
import json
import time

from distance_certificate import load, save
from snaperz import height
from template_synthesis import Template, catalan_domain, first_state, select_value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=["full", "color", "certificate"])
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--input")
    parser.add_argument("--output")
    args = parser.parse_args()
    start = time.perf_counter()
    if args.mode == "certificate":
        diagram, source, _, _ = load(args.input)
        # Neither the supplied phase values, period nor midpoint enter the
        # equations: erase labels and count the domain from scratch.
        domain = diagram.membership(source)
        diagram.collect(domain)
    else:
        diagram, domain = catalan_domain(args.n, color=0 if args.mode == "color" else None)
    n = diagram.n
    metrics = diagram.stats(domain)
    print(json.dumps({"stage": "domain", "n": n, "mode": args.mode,
                      "domain": metrics, "seconds": time.perf_counter() - start}), flush=True)
    template = Template(diagram, domain)
    start = time.perf_counter()
    system, stats = template.equations(countdown=args.mode == "certificate")
    print(json.dumps({"stage": "equations", **stats,
                      "nullity": template.variables - len(system.pivots),
                      "seconds": time.perf_counter() - start}), flush=True)
    if args.mode != "certificate" or system.inconsistent:
        return
    start = time.perf_counter()
    values = system.solution()
    expr, scale = template.instantiate(values)
    assert scale == 1
    root = (n,) + (0,) * (n - 1)
    expr = diagram.shift(expr, -diagram.evaluate(expr, root))
    period = metrics["cardinality"]
    midpoint, subproblems = None, 0
    if period % 2 == 0:
        selected, subproblems = select_value(diagram, expr, period // 2)
        assert selected is not None and diagram.stats(selected)["cardinality"] == 1
        midpoint = first_state(diagram, selected)
    assert diagram.verify(expr, period, midpoint)
    epsilon = int(midpoint is not None and height(midpoint) == 1)
    if args.output:
        save(args.output, diagram, expr, period, midpoint)
    print(json.dumps({"stage": "synthesized", "verified": True, "period": period,
                      "epsilon": epsilon, "pulses": (1 + epsilon) * period - n + 1,
                      "midpoint_subproblems": subproblems,
                      "nodes": diagram.stats(expr)["nodes"],
                      "seconds": time.perf_counter() - start}), flush=True)


if __name__ == "__main__":
    main()
