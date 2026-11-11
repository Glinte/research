"""Reproduce the short-program obstruction, controls, and synthesis search."""

import json

from arithmetic_return_family import Family
from return_family_certificate import certify, discover
from return_program_search import (canonical_samples, literal_word, root_sample,
    shortest_endpoint_program, synthesize_aeapa, topology_audit, weight_filter)
from snaperz import sweep


def physical_check(sample):
    width, duration = sample["physical_width"], sample["duration"]
    current = (width,) + (0,)*(width-1)
    for time in range(1, duration+1):
        current = sweep(current)
        assert (current[0] >= 18 and current[1:18] == (0,)*17) == (time == duration)
    suffix = current[18:]
    for _ in range(16):
        suffix = sweep(suffix)
    assert (current[0]-17,) + suffix == tuple(sample["output"])
    return {"physical_width": width, "first_return_time": duration,
            "literal_physical_sweeps": duration, "physical_gate_evaluations": duration*(width-1),
            "normalization_sweeps": 16,
            "normalization_gate_evaluations": 16*max(0, width-19)}


def audit():
    controls = []
    for d, q, removed in ((1, 0, 1), (3, 1, 1), (5, 0, 1), (5, 0, 5), (15, 15, 8)):
        found = discover(d, q, removed)
        assert found["status"] == "candidate"
        controls.append(certify(d, q, removed, found["intermediate_heads"]))
    samples = {m: root_sample(m) for m in (7, 12, 13)}
    topology = [{"sample": samples[m], "audit": topology_audit(samples[m], powers)}
                for m, powers in ((7, 2), (13, 3))]
    inverse_topology = [{"sample": samples[m], "audit": topology_audit(samples[m], powers, inverse_exchange=True)}
                        for m, powers in ((7, 2), (13, 3))]
    assert all(not p["contains_target"] for case in topology for p in case["audit"]["patterns"])
    assert all(not p["contains_target"] for case in inverse_topology for p in case["audit"]["patterns"])
    four = topology_audit(samples[13], 4, patterns=["AEAPA"])
    assert four["patterns"][0]["contains_target"]
    parameters = {(u, w) for u in range(468) for w in range(468-u)}
    filters = []
    for dimension in range(1, 7):
        parameters, record = weight_filter(root_sample(dimension), parameters)
        filters.append(record)
    assert not parameters
    variable, variable_audit = weight_filter(samples[12])
    assert not variable
    endpoint_programs = []
    for dimension in (7, 12, 13):
        result = shortest_endpoint_program(samples[dimension])
        if result["status"] == "shortest_endpoint_program":
            e = result["exponents"]
            word = [{"operator": "E"}, {"operator": "P", "exponent": e["w"]},
                    {"operator": "A", "exponent": e["v"]}, {"operator": "P", "exponent": e["u"]}]
            output, work = literal_word(samples[dimension]["input"], word)
            assert output == samples[dimension]["output"]
            assert work["gate_evaluations"] == result["execution_gate_evaluations"]
        endpoint_programs.append({"physical_width": dimension+17, "result": result})
    training, laps = [], []
    for dimension in range(1, 13):
        rows, metadata = canonical_samples(dimension)
        training.extend(rows)
        laps.append(metadata)
    exponent_library = list(range(-128, 129)) + [-467, -466, -435, 435, 466, 467]
    learned = synthesize_aeapa(training, exponent_library)
    learned["training_laps"] = laps
    assert learned["status"] == "no_fixed_program_in_library"
    return {"scope": "exact finite canonical counterexamples to specified program classes; no general time lower bound",
            "operator_convention": "program words list application order from left to right",
            "known_universal_controls": controls,
            "integer_power_topology_obstructions": topology,
            "inverse_exchange_topology_obstructions": inverse_topology,
            "four_block_endpoint_witness": four,
            "independent_physical_checks": [physical_check(samples[m]) for m in (7, 12, 13)],
            "constant_clock_parameter_filter": filters,
            "variable_clock_parameter_counterexample": {"sample": samples[12], "audit": variable_audit},
            "shortest_three_block_endpoint_programs": endpoint_programs,
            "fixed_four_block_synthesis": learned,
            "limitations": ["at most one exchange, in either direction, in the unbounded-exponent obstruction",
                            "larger words, more exchanges, and other coordinate changes remain possible",
                            "fixed-parameter synthesis only excludes the explicit finite library",
                            "orbit tables are charged discovery work and can have exponential size",
                            "short endpoint words do not supply an elapsed-time constructor or midpoint decoder"]}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
