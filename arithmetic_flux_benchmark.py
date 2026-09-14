"""Complete canonical paired-return counts with independent literal replay.

This benchmark measures the explicit work of the exact induced map. It
does not label a polynomial-factor speedup as subexponential counting.
"""

import argparse
import json
from time import perf_counter

from root_flux_relations import paired_count
from snaperz import sweep


def literal_verify(width, result):
    root = (width,) + (0,) * (width - 1)
    state, midpoint = root, None
    period = result["period"]
    for time in range(1, period + 1):
        state = sweep(state)
        if period % 2 == 0 and time == period // 2:
            midpoint = state
        if state == root:
            if time != period:
                raise AssertionError("claimed return is not primitive")
            break
    if state != root or midpoint != result["midpoint"]:
        raise AssertionError("period or midpoint disagrees with physical replay")
    epsilon = int(midpoint is not None and midpoint[-1] > 0)
    if result["pulses"] != (1 + epsilon) * period - width + 1:
        raise AssertionError("incorrect physical pulse conversion")
    return {"literal_sweeps": period, "literal_gate_evaluations": period * (width - 1),
            "primitive_period_midpoint_and_pulses_agree": True}


def benchmark(width, max_blocks=150000):
    start = perf_counter()
    result = paired_count(width, max_blocks)
    result["count_seconds"] = perf_counter() - start
    if result["status"] == "complete":
        start = perf_counter()
        result["verification"] = literal_verify(width, result)
        result["verification_seconds"] = perf_counter() - start
        result["block_constructions_including_midpoint"] = (
            result["paired_blocks"] + result["midpoint_blocks"])
        result["sweeps_per_period_block"] = result["period"] / result["paired_blocks"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--widths", type=int, nargs="+", default=[12, 17, 24, 31, 35, 50])
    parser.add_argument("--max-blocks", type=int, default=150000)
    args = parser.parse_args()
    for width in args.widths:
        print(json.dumps(benchmark(width, args.max_blocks), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
