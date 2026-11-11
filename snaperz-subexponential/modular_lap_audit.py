"""Audit exact lap certification and the interval-clock representation bound."""

import hashlib
import json
from math import lcm
from pathlib import Path

from coordinate_lap_certificates import explicit_cycle
from flow_grammar_obstruction import sweep_with_trace
from modular_lap_certificates import (ModularLap, TimeProgram, periodic_word, reference_modular_lap,
                                      sparse_defect_modular_lap, verify_modular_lap)
from snaperz import height


def clock_footprint(certificate):
    pending, seen, cuts, moduli = list(certificate.coordinates), set(), set(), set()
    while pending:
        index = pending.pop()
        if index in seen:
            continue
        seen.add(index)
        node = certificate.program.nodes[index]
        if node.kind == "cut" and 0 < node.arguments[0] < certificate.horizon:
            cuts.add(node.arguments[0])
        if node.kind == "pulse":
            moduli.add(node.arguments[0])
        if node.kind != "value":
            pending.extend(node.arguments[-2:])
    period = 1
    for modulus in moduli:
        period = lcm(period, modulus)
    return {"coordinate_reachable_nodes": len(seen), "distinct_time_cuts": len(cuts),
            "global_moduli": sorted(moduli), "common_clock_period": period,
            "primitive_duration_upper_bound": (len(cuts)+1)*period}


def audit():
    comparisons = []
    for n in (*range(1, 13), 16, 20):
        certificate = reference_modular_lap(n)
        result = verify_modular_lap(certificate)
        rows = explicit_cycle((n,)+(0,)*(n-1))
        p = len(rows)
        epsilon = int(p % 2 == 0 and height(rows[p//2]) == 1)
        assert result["status"] == "accepted_exactly"
        assert (result["period"], result["epsilon"], result["pulses"]) == (p, epsilon, (1+epsilon)*p-n+1)
        footprint = clock_footprint(certificate)
        assert footprint["common_clock_period"] == 1
        assert footprint["distinct_time_cuts"] == p-1
        comparisons.append({"width": n, "construction": certificate.construction, "verification": result,
                            "clock_footprint": footprint, "independent_validation_sweeps": p,
                            "independent_validation_gates": p*(n-1)})
    periodic = []
    for n in (2, 3, 4):
        rows = explicit_cycle((n,)+(0,)*(n-1))
        traces = [sweep_with_trace(row)[1] for row in rows]
        program = TimeProgram()
        coordinates = tuple(periodic_word(program, [row[i] for row in rows]) for i in range(n))
        pre = tuple(periodic_word(program, [row[i] for row in traces]) for i in range(n-1))
        certificate = ModularLap(n, len(rows), program, coordinates, pre, {})
        result = verify_modular_lap(certificate)
        assert result["status"] == "accepted_exactly"
        footprint = clock_footprint(certificate)
        assert footprint["distinct_time_cuts"] == 0 and footprint["common_clock_period"] == len(rows)
        periodic.append({"width": n, "construction": {"reference_sweeps": len(rows),
                                                      "reference_gates": len(rows)*(n-1),
                                                      "annotation_gates": len(rows)*(n-1),
                                                      "compiled_values": len(rows)*(2*n-1)},
                         "verification": result, "clock_footprint": footprint})
    false_laps = []
    for n in (4, 16, 32, 64):
        certificate = sparse_defect_modular_lap(n)
        early = verify_modular_lap(certificate, max_patterns=8)
        full = verify_modular_lap(certificate, max_patterns=8, primitive_clock_check=False)
        assert early["reason"] == "repeated_state_inside_clock_interval"
        assert early["local_clock_period"] == 3 and early["witness_times"] == (n, n+3)
        assert full["reason"] == "violated_local_equation" and full["witness_time"] == n-1
        assert full["maximum_local_pulses"] <= 3
        first, second = early["witness_times"]
        assert tuple(certificate.program.at(root, first) for root in certificate.coordinates) == tuple(
            certificate.program.at(root, second) for root in certificate.coordinates)
        false_laps.append({"width": n, "horizon": certificate.horizon, "construction": certificate.construction,
                           "clock_footprint": clock_footprint(certificate),
                           "early_duplicate_filter": early, "full_local_check_without_early_filter": full})
    capped = verify_modular_lap(reference_modular_lap(4), max_work=1)
    assert capped["status"] == "inconclusive" and "period" not in capped
    here = Path(__file__).resolve().parent
    names = ("modular_lap_certificates.py", "modular_lap_audit.py", "test_modular_lap_certificates.py",
             "modular_pulse_filters.py", "coordinate_lap_certificates.py", "flow_grammar_obstruction.py", "snaperz.py")
    return {"description": "Exact local arithmetic lap verification and a small-clock representation obstruction",
            "canonical_interval_certificates": comparisons, "canonical_pulse_certificates": periodic,
            "rare_defect_controls": false_laps, "budget_control": capped,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "All canonical audit certificates are built after full paid reference simulation",
                "The interval constructor needs p_n-1 time cut points and has no asymptotic advantage",
                "No constructor from n with subexponential size and small local pulse dependencies is known",
                "Only single-residue modular predicates and fixed time comparisons are verified by the engine",
                "A small common clock period rules out improvement of the simulation complexity class, not all arithmetic methods",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
