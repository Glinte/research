"""Full-lap discovery and independent physical checks of head-window witnesses."""

import argparse
import hashlib
import json
import subprocess

from head_observation import certify_family_prefix, weighted_witness
from modular_clock_audit import head_lap
from reset_word_grammar import TEMPLATE, reset_heights


def run(executable, *arguments):
    return [json.loads(line) for line in subprocess.check_output(
        [executable, *map(str, arguments)], text=True).splitlines()]


def audit(executable):
    certificates = []
    for clock in (939, 941):
        certificate = certify_family_prefix(clock)
        check = run(executable, "prefix", clock)[0]
        assert check["section_times"] == certificate["section_times"]
        trace = bytes(value for state in check["cycle"] for value in state)
        assert hashlib.sha256(trace).hexdigest() == certificate["physical_cycle_sha256"]
        certificate["independent_cpp_trace_matches"] = True
        certificates.append(certificate)
    widths = list(range(17, 25)) + [31, 35, 41, 44, 50, 56, 60, 64, 69, 72]
    records = run(executable, "laps", 30000000, *widths)
    checks, python_work, paired_work = [], 0, 0
    for record in records:
        assert record["status"] == "complete", record
        word = record.pop("residual")
        width, period = record["width"], record["period"]
        assert record["template_matches"] and record["reset_events"] == 112 * len(word)
        assert sum(word) + 466 * len(word) == period
        assert min(word) >= 1 and max(word) == width - 16 and word.count(width - 16) == 1
        if width <= 24:
            heads = head_lap(width)
            python_work += len(heads)
            raw = reset_heights(heads)
            assert len(heads) == period and [v - 16 for v in raw[::112]] == word
            assert all(tuple(raw[i + 1:i + 112]) == TEMPLATE for i in range(0, len(raw), 112))
        record["residual_symbols"] = len(word)
        # The literal exporter deterministically regenerates the word. Keep a
        # digest rather than committing multi-megabyte physical histories.
        encoded = json.dumps(word, separators=(",", ":")).encode()
        record["residual_sha256"] = hashlib.sha256(encoded).hexdigest()
        witness = weighted_witness(word)
        record["separation"] = witness
        if width in (24, 31, 64):
            first, second = witness["physical_start_times"]
            horizon = witness["matching_physical_sweeps"]
            pair = run(executable, "pair", width, first, second, horizon)[0]
            assert pair["first_state"] != pair["second_state"]
            assert pair["matching_head_samples"] == horizon and pair["separated"]
            assert pair["next_physical_heads"] == [x + 16 for x in witness["next_residual_heads"]]
            paired_work += pair["reachability_sweeps"] + pair["pair_sweep_evaluations"]
            checks.append(pair)
    capped = run(executable, "laps", 100, 31)[0]
    assert capped["status"] == "capped" and capped["period"] is None
    return {
        "scope": "uniform observation obstruction and finite canonical witnesses; no canonical asymptotic bound",
        "finite_interface_certificates": certificates,
        "records": records, "literal_pair_checks": checks,
        "work": {"cpp_lap_sweeps": sum(r["literal_sweeps"] for r in records),
                 "finite_prefix_physical_sweeps_per_implementation": 939 + 941,
                 "cpp_reference_template_sweeps": 2 * 467,
                 "python_crosscheck_sweeps": python_work,
                 "cpp_reachability_and_pair_sweeps": paired_work,
                 "capped_check_sweeps": capped["literal_sweeps"]},
        "capped_check": {k: v for k, v in capped.items() if k != "residual"},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("executable")
    args = parser.parse_args()
    print(json.dumps(audit(args.executable), indent=2))
