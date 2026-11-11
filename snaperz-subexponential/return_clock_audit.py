"""Reproducible finite witnesses for the total-clock homomorphism."""

import argparse
import json
from pathlib import Path

from return_clock_lattice import section_certificate


def audit():
    cases = [(removed, 4) for removed in range(1, 21)]
    cases += [(5, dimension) for dimension in (1, 2, 3)]
    records = [section_certificate(removed, dimension,
                                  verify_saturation=(removed, dimension) in ((5, 4), (17, 4)))
               for removed, dimension in cases]
    assert all(record["status"] != "incomplete" for record in records)
    low = {r["dimension"]: r for r in records if r["removed"] == 5}
    first, second = low[1]["total_clock"], low[2]["total_clock"]
    ordinary, exchanges = 3 * first - second, second - 2 * first
    predicted = low[3]["domain_size"] * ordinary + low[3]["head_sum"] * exchanges
    assert predicted != low[3]["total_clock"]
    return {"scope": "all reduced section inputs; no canonical-only or general counting lower bound",
            "records": records,
            "width_uniform_five_zero_word": {
                "ordinary_exponent_sum_forced": ordinary,
                "exchange_exponent_sum_forced": exchanges,
                "dimension_three_predicted_total": predicted,
                "dimension_three_actual_total": low[3]["total_clock"]},
            "physical_sweeps": sum(r["physical_sweeps"] for r in records),
            "physical_gate_evaluations": sum(r["physical_gate_evaluations"] for r in records),
            "normalization_gate_evaluations": sum(r["normalization_gate_evaluations"] for r in records),
            "family_gate_evaluations": sum(r["family_gate_evaluations"] for r in records)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    payload = json.dumps(audit(), indent=2) + "\n"
    if args.output:
        args.output.write_text(payload)
    else:
        print(payload, end="")
