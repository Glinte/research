"""Oracle-compress a canonical orbit, then verify the arithmetic certificate."""

import argparse
import json
import time

from distance_diagram import DistanceDiagram
from snaperz import height, sweep


def experiment(n, order, max_steps, verify=True, certificate=None):
    start = time.perf_counter()
    root = (n,) + (0,) * (n - 1)
    cycle, x = [], root
    for _ in range(max_steps):
        cycle.append(x)
        x = sweep(x)
        if x == root:
            break
    else:
        print(json.dumps({"stage": "orbit_limit", "n": n, "max_steps": max_steps}), flush=True)
        return
    enumeration_seconds = time.perf_counter() - start
    p = len(cycle)
    midpoint = cycle[p // 2] if p % 2 == 0 else None
    epsilon = int(midpoint is not None and height(midpoint) == 1)
    diagram = DistanceDiagram(n, order)
    start = time.perf_counter()
    expr, trie_nodes = diagram.from_rows((x, (-t) % p) for t, x in enumerate(cycle))
    construction_seconds = time.perf_counter() - start
    del cycle
    weighted = diagram.stats(expr)
    if certificate is not None:
        from distance_certificate import save
        save(certificate, diagram, expr, p, midpoint)
    membership = diagram.membership(expr)
    unweighted = diagram.stats(membership)
    diagram.collect(expr)
    print(json.dumps({"stage": "built", "n": n, "order": order, "period": p,
                      "epsilon": epsilon, "pulses": (1 + epsilon) * p - n + 1,
                      "enumeration_seconds": enumeration_seconds,
                      "construction_seconds": construction_seconds, "trie_nodes": trie_nodes,
                      "weighted": weighted, "membership": unweighted}), flush=True)
    if not verify:
        return
    start = time.perf_counter()
    progress = []

    def observe(row):
        progress.append(row)
        print(json.dumps({"stage": "gate", **row}), flush=True)

    verified = diagram.verify(expr, p, midpoint, observe)
    print(json.dumps({"stage": "verified", "verified": verified,
                      "verification_seconds": time.perf_counter() - start,
                      "max_allocated_nodes": max((r["allocated_nodes_before_gc"] for r in progress),
                                                 default=weighted["nodes"]),
                      "max_current_nodes": max((r["current_nodes"] for r in progress),
                                               default=weighted["nodes"])}), flush=True)
    assert verified


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("--order", choices=["forward", "reverse"], default="forward")
    parser.add_argument("--max-steps", type=int, default=200000)
    parser.add_argument("--no-verify", action="store_true")
    parser.add_argument("--certificate", help="save the distance diagram and midpoint witness as JSON")
    args = parser.parse_args()
    experiment(args.n, args.order, args.max_steps, not args.no_verify, args.certificate)


if __name__ == "__main__":
    main()
