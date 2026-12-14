"""Separate literal canonical checks from deductions using supplied counts."""

import csv
import hashlib
import json
from pathlib import Path

from return_period_sieve import family_parameter_sieve, period_candidates, sieve
from scalar_counter import streaming_count


def audit():
    source = Path(__file__).with_name("data") / "pulses-12gt.csv"
    supplied = {int(row["length"]): int(row["pulses"])
                for row in csv.DictReader(source.read_text().splitlines())}
    possible = {width: period_candidates(width, pulses)
                for width, pulses in supplied.items()}
    records = [sieve(removed, possible) for removed in range(1, max(supplied))
               if removed + 1 in supplied]
    literal = []
    for width in range(1, 41):
        result = streaming_count(width)
        result.pop("elapsed_seconds")
        assert result["status"] == "verified"
        assert result["pulses"] == supplied[width]
        assert result["period"] in possible[width]
        literal.append(result)
    exact = {row["length"]: row["period"] for row in literal}
    verified = [sieve(removed, {n: (p,) for n, p in exact.items()})
                for removed in range(1, 39)]
    survivors = [row["removed"] for row in records
                 if row["status"] == "compatible_necessary_conditions"]
    parameters = [family_parameter_sieve(removed, exact) for removed in survivors]
    assert survivors == [1, 2, 3, 4, 7, 8, 15, 16]
    assert all(row["status"] == "rejected_by_periods" for row in records
               if 17 <= row["removed"] <= 95 or
               97 <= row["removed"] <= 133 and row["removed"] % 2)
    assert {row["removed"]: row["surviving_parameters"] for row in parameters
            if row["surviving_parameters"]} == {
                1: [(1, 0)], 2: [(3, 1)], 3: [(5, 0)],
                4: [(7, 5)], 8: [(15, 15)], 16: [(31, 435)]}
    return {
        "scope": "necessary signatures only; no unbounded impossibility or fast canonical counter",
        "model": "arbitrary G_m permutation of C_m with root (m,0,...,0), duration x[0]+c_R for all m>=1",
        "source": {"path": "data/pulses-12gt.csv",
                   "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                   "measurements": len(supplied),
                   "provenance": "supplied measurements with the width 94 recount, independently recomputed here through width 40"},
        "supplied_data_summary": {
            status: [row["removed"] for row in records if row["status"] == status]
            for status in ("rejected_by_periods", "compatible_necessary_conditions", "insufficient_data")},
        "supplied_data_sieve": records,
        "literal_counts": literal,
        "literal_period_sieve": verified,
        "arithmetic_family_parameter_sieve": parameters,
        "work": {
            "supplied_data_sieve_orbit_sweeps": 0,
            "supplied_data_integer_comparisons": sum(row["integer_comparisons"] for row in records),
            "independent_literal_sweeps": sum(row["sweep_evaluations"] for row in literal),
            "arithmetic_tables": {
                key: sum(row["work"][key] for row in parameters)
                for key in parameters[0]["work"]},
        },
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
