"""Reproducible finite audit of the uniform boundary compiler."""

import argparse
from dataclasses import asdict, is_dataclass
from itertools import product
import json

from boundary_word_induction import Op, canonical_count, count_word, lift_word
from snaperz import reference_count
from test_boundary_word_induction import direct


def word_audit():
    counts = {"words": 0, "exact_cycles": 0, "unsupported_cycles": 0,
              "positive_even_cycles": 0, "exact_midpoints": 0,
              "unsupported_midpoints": 0}
    first_gap = None
    alphabet = (Op("P"), Op("P", -1), Op("E"), Op("E", -1))
    for length in range(1, 6):
        for word in product(alphabet, repeat=length):
            counts["words"] += 1
            result = count_word(word, 6, base_width=3)
            if result["status"] != "exact_word_cycle":
                counts["unsupported_cycles"] += 1
                continue
            counts["exact_cycles"] += 1
            root = current = (6, 0, 0, 0, 0, 0)
            clock, path = 0, []
            while True:
                following, duration = direct(word, current)
                path.append((current, duration))
                clock += duration
                current = following
                if current == root:
                    break
            assert (len(path), clock) == (result["source_iterations"], result["weighted_period"])
            if clock <= 0 or clock % 2 or any(t <= 0 for _, t in path):
                continue
            counts["positive_even_cycles"] += 1
            result = count_word(word, 6, base_width=3, midpoint=True)
            if result["midpoint_status"] != "exact":
                counts["unsupported_midpoints"] += 1
                if first_gap is None:
                    first_gap = {"word": word, "result": result}
                continue
            counts["exact_midpoints"] += 1
            remaining = clock//2
            for state, duration in path:
                if remaining < duration:
                    break
                remaining -= duration
            assert result["midpoint_edge"] == {"source_state": state, "remaining_time": remaining}
    return {"dimension": 6, "base_width": 3, "alphabet": alphabet,
            "maximum_word_length": 5, "counts": counts, "first_midpoint_gap": first_gap}


def audit():
    canonical = [canonical_count(width, base_width=4) for width in range(2, 10)]
    seeds = [canonical_count(removed+4, removed, base_width=4)
             for removed in (2, 3, 4, 8, 16)]
    for result in canonical+seeds:
        if result["status"] == "exact_canonical_count":
            assert {key: result[key] for key in ("period", "epsilon", "pulses")} == reference_count(result["width"])
    huge = count_word(lift_word((Op("A", 10**100+3),)), 4, base_width=3)
    return {"scope": "exact finite checks; no canonical asymptotic bound",
            "canonical_base_width_4": canonical, "certified_seeds": seeds,
            "large_power_control": huge, "signed_word_audit": word_audit()}


def serialize(value):
    if is_dataclass(value):
        return asdict(value)
    raise TypeError(type(value).__name__)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = audit()
    with open(args.output, "w") as stream:
        json.dump(result, stream, default=serialize, indent=2)
        stream.write("\n")
    print(json.dumps(result["signed_word_audit"]["counts"], sort_keys=True))
