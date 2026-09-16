"""Reproduce exact-count comparisons and bounded cache-scaling measurements."""

import argparse
import json
import time

from scalar_counter import streaming_count
from spacetime_counter import BudgetExceeded, SpacetimeCounter


def measure(n, max_queries, baseline_timeout):
    counter = SpacetimeCounter(n, max_queries=max_queries)
    horizons = []

    def progress(exponent, summary, statistics):
        horizons.append({"exponent": exponent, "visits": summary.visits,
                         "first_hits": summary.hits, "queries": statistics["queries"]})

    started = time.monotonic()
    try:
        result = {"status": "exact", **counter.count(progress=progress)}
    except BudgetExceeded as error:
        result = {"status": "query_limit", "reason": str(error),
                  "statistics": counter.statistics()}
    result.update({"length": n, "max_queries": max_queries,
                   "elapsed_seconds": time.monotonic() - started,
                   "completed_horizons": horizons})
    baseline = streaming_count(n, timeout=baseline_timeout)
    result["baseline"] = baseline
    if result["status"] == "exact" and baseline["status"] == "verified":
        assert all(result[key] == baseline[key] for key in ("period", "epsilon", "pulses"))
        result["queries_per_period"] = result["statistics"]["queries"] / result["period"]
        result["seconds_over_scalar"] = result["elapsed_seconds"] / baseline["elapsed_seconds"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lengths", nargs="+", type=int, required=True)
    parser.add_argument("--max-queries", type=int, default=250000)
    parser.add_argument("--baseline-timeout", type=float, default=3.0)
    args = parser.parse_args()
    for n in args.lengths:
        print(json.dumps(measure(n, args.max_queries, args.baseline_timeout), sort_keys=True),
              flush=True)


if __name__ == "__main__":
    main()
