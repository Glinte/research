"""Audit controller minima using previously verified periods and fresh checks."""

import hashlib
import json
from pathlib import Path

from return_controller import (minimum_controller, prime_certificate,
                               two_mode_fit, two_section_witness,
                               verify_controller_witness)
from scalar_counter import streaming_count


def audit():
    source = Path(__file__).with_name("results") / "return-period-signatures.json"
    earlier = json.loads(source.read_text())
    counts = {row["length"]: row for row in earlier["literal_counts"]}
    records = []
    for removed in range(1, 39):
        p, q = counts[removed + 1]["period"], counts[removed + 2]["period"]
        result = minimum_controller(p, q)
        assert result["status"] == "exact_two_width_minimum"
        assert verify_controller_witness(p, q, result["witness"])
        if q % p == 0:
            assert result["witness"]["controller_states"] ** 2 >= p
        result["removed"] = removed
        records.append(result)
    assert [row["removed"] for row in records if row["witness"]["controller_states"] == 1] == [
        1, 2, 3, 4, 7, 8, 15, 16]
    literal = []
    for width in (18, 19, 21, 22, 29, 30, 35, 36):
        result = streaming_count(width)
        result.pop("elapsed_seconds")
        assert result["status"] == "verified"
        assert all(result[key] == counts[width][key] for key in ("period", "epsilon", "pulses"))
        literal.append(result)
    primes = [prime_certificate(counts[width]["period"]) for width in (29, 35)]
    assert all(row["prime"] for row in primes)
    canonical = two_section_witness()
    return {
        "scope": "exact relaxed-controller bounds and a canonical section counterexample; original counting goal open",
        "source": {"path": "results/return-period-signatures.json",
                   "sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                   "used": "independently replayed physical counts through width 40; no larger supplied measurements used"},
        "controller_minima": records,
        "fresh_physical_checks": literal,
        "prime_certificates": primes,
        "mode_dependent_escape_at_removed_17": two_mode_fit(468, 936),
        "canonical_two_section_counterexample": canonical,
        "work": {"controller_b_values_tested": sum(row["b_values_tested"] for row in records),
                 "controller_divisors_tested": sum(row["divisors_tested"] for row in records),
                 "controller_states_materialized": 0,
                 "fresh_physical_sweeps": sum(row["sweep_evaluations"] for row in literal),
                 "counterexample_physical_sweeps": canonical["independent_physical_sweeps"],
                 "counterexample_normalizing_tail_sweeps": canonical["normalizing_tail_sweeps"],
                 "counterexample_family_work": canonical["family_work"]},
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
