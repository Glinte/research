"""Reproduce prefix-refinement and excluded-short-cycle canonical bounds."""

import argparse
import json
from math import log2
from pathlib import Path
from time import perf_counter

from canonical_period_bounds import exclude_short_cycles, prefix_bounds
from short_cycle_count import fixed_counts


def audit(path):
    with path.open("w") as out:
        for n in (5, 8, 12, 17, 24, 31, 35, 50, 100, 250):
            lower, upper = 1, None
            for width in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32):
                if width > n:
                    continue
                start = perf_counter()
                result = prefix_bounds(n, width, max_nodes=100000, max_edges=1000000)
                lower = max(lower, result["period_lower"])
                upper = result["period_upper"] if upper is None else min(upper, result["period_upper"])
                result.update({"variant": "prefix_refinement",
                               "combined_period_lower": lower,
                               "combined_period_upper": upper,
                               "combined_log2_gap": log2(upper) - log2(lower),
                               "saved_upper_bits": log2(result["catalan_bound"]) - log2(upper),
                               "seconds": round(perf_counter() - start, 6)})
                out.write(json.dumps(result, sort_keys=True) + "\n")
                out.flush()

        counts = {t: fixed_counts(500, t) for t in range(1, 6)}
        for n in (5, 8, 12, 24, 50, 100, 250, 500):
            result = exclude_short_cycles(n, [0] + [counts[t][n] for t in range(1, 6)])
            result.update({"variant": "excluded_short_cycles",
                           "log2_excluded_fraction": log2(result["excluded_states"])
                           - log2(result["catalan_bound"])})
            out.write(json.dumps(result, sort_keys=True) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path,
                        default=Path("results/canonical-period-bounds.jsonl"))
    args = parser.parse_args()
    audit(args.output)
