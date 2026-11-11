"""Complete or explicitly capped contact-transfer certificates and controls."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from eroding_prefix import ErasureClassifier
from periodic_contact_transfer import ContactGraph, contact_graph
from snaperz import states, sweep


def audit(max_period=24, max_width=12, max_nodes=20000000):
    classifier = ErasureClassifier()
    expected = {period: [1] for period in range(1, max_period+1)}
    literal = {"states": 0, "cycles": 0, "sweeps": 0, "gates": 0,
               "prefix_minimum_checks": 0}
    for n in range(1, max_width+1):
        seen, period_counts = set(), Counter()
        for x in states(n):
            if x in seen:
                continue
            y, length, minima = x, 0, [n]*n
            while y not in seen:
                seen.add(y)
                height = 0
                for i, value in enumerate(y):
                    height += value-1
                    minima[i] = min(minima[i], height)
                y = sweep(y)
                length += 1
            core, _ = classifier.classify(x)
            positive = [i+1 for i, value in enumerate(minima) if value]
            assert core == (1+max(positive) if positive else 0)
            literal["prefix_minimum_checks"] += n
            literal["cycles"] += 1
            literal["sweeps"] += length
            literal["gates"] += length*(n-1)
            if core == 0:
                period_counts[length] += length
        literal["states"] += len(seen)
        for period in expected:
            expected[period].append(sum(number for divisor, number in period_counts.items()
                                        if period % divisor == 0))

    profiles = []
    for period in range(1, max_period+1):
        graph = contact_graph(period, max_frontiers=200000,
                              max_columns=2000000, max_nodes=max_nodes)
        if isinstance(graph, ContactGraph):
            assert graph.counts(max_width) == expected[period]
            result = graph.all_width_summary()
            result["literal_prefix_verified_through_width"] = max_width
        else:
            result = graph
        profiles.append(result)
        print(period, result["status"], flush=True)
    here = Path(__file__).resolve().parent
    names = ("periodic_contact_transfer.py", "periodic_contact_audit.py",
             "short_cycle_count.py", "root_terminal_observation.py",
             "eroding_prefix.py", "snaperz.py")
    return {
        "description": "Exact erodible contact-transfer counting with time-rotation multiplicities",
        "max_period": max_period, "literal_max_width": max_width,
        "max_temporal_walk_nodes_per_profile": max_nodes,
        "literal_cycle_work": literal, "erasure_work": classifier.statistics(),
        "literal_fixed_counts": expected, "profiles": profiles,
        "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                          for name in names},
        "limitations": [
            "A budget result makes no all-width claim",
            "No proof of acyclicity for every supplied period",
            "No infinite erodible Snaperz family inferred from synthetic graph controls",
            "No canonical component selection or subexponential pulse-count algorithm",
        ],
    }


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    parser.add_argument("--max-period", type=int, default=24)
    parser.add_argument("--max-width", type=int, default=12)
    parser.add_argument("--max-nodes", type=int, default=20000000)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_period, args.max_width,
                                                args.max_nodes), indent=2)+"\n")
