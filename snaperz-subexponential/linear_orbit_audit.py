"""Replay canonical head sequences and certify their exact linear ranks."""

import argparse
import hashlib
import json
from pathlib import Path

from arithmetic_return_family import canonical_count
from linear_orbit_obstruction import (cyclic_rank_mod_prime,
    cyclic_rank_over_rationals, period_bounds)
from scalar_counter import _advance
from snaperz import reference_count


def head_orbit(width, max_sweeps=1000000):
    if any(type(v) is not int or v < 1 for v in (width, max_sweeps)):
        raise ValueError("positive integer width and sweep budget required")
    state = [width] + [0] * (width - 1)
    heads, terminals = [], []
    for step in range(1, max_sweeps + 1):
        heads.append(state[0])
        terminals.append(int(state[-1] > 0))
        _advance(state)
        if state[0] == width:
            assert state == [width] + [0] * (width - 1)
            epsilon = terminals[step // 2] if step % 2 == 0 else 0
            return {"status": "complete", "width": width, "period": step,
                    "epsilon": epsilon, "pulses": (1 + epsilon) * step - width + 1,
                    "heads": heads, "literal_gate_evaluations": step * (width - 1)}
    return {"status": "sweep_limit", "width": width, "sweep_budget": max_sweeps,
            "literal_gate_evaluations": max_sweeps * (width - 1)}


def analyze_width(width, max_sweeps=1000000):
    record = head_orbit(width, max_sweeps)
    if record["status"] != "complete":
        return record
    heads = record.pop("heads")
    independent = (reference_count(width) if width <= 16 else
                   canonical_count(width, removed=16, max_steps=max_sweeps))
    assert all(independent[key] == record[key] for key in ("period", "epsilon", "pulses"))
    record["independent_check"] = ("full-state reference orbit" if width <= 16
                                    else "certified 16-coordinate family evaluator")
    if width > 16:
        record["independent_check_work"] = independent["total_statistics"]
    record["head_sequence_sha256"] = hashlib.sha256(
        json.dumps(heads, separators=(",", ":")).encode()).hexdigest()
    record["head_sum"] = sum(heads)
    record["head_square_sum"] = sum(value * value for value in heads)
    assert heads.count(width) == 1
    record["bounds"] = period_bounds(record["period"])
    record["exact_head_rank"] = cyclic_rank_over_rationals(heads)
    assert record["exact_head_rank"]["rank"] >= record["bounds"][
        "linear_positive_mean_observable_dimension"]
    if record["period"] <= 2000:
        record["independent_modular_rank"] = cyclic_rank_mod_prime(heads)
        assert record["independent_modular_rank"]["rank"] <= record["exact_head_rank"]["rank"]
    return record


def audit(widths, max_sweeps):
    records = [analyze_width(width, max_sweeps) for width in widths]
    complete = [record for record in records if record["status"] == "complete"]
    return {"scope": "exact finite canonical ranks; no all-width full-head-rank claim",
            "widths": list(widths), "sweep_budget_per_width": max_sweeps,
            "complete_widths": len(complete),
            "full_head_rank_widths": [r["width"] for r in complete
                                      if r["exact_head_rank"]["rank"] == r["period"]],
            "literal_sweeps": sum(r.get("period", max_sweeps) for r in records),
            "literal_gate_evaluations": sum(r["literal_gate_evaluations"] for r in records),
            "rank_input_terms_scanned": sum(r["exact_head_rank"]["input_terms_scanned"]
                                             for r in complete),
            "records": records}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--widths", type=int, nargs="+", default=list(range(1, 41)) + [50])
    parser.add_argument("--max-sweeps", type=int, default=1000000)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = audit(args.widths, args.max_sweeps)
    payload = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")
