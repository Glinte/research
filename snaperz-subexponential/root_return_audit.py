"""Audit the automatic stopped-prefix baseline, including incomplete budgets."""

import hashlib
import json
from pathlib import Path

from root_return_circuits import (StoppedCertificate, compile_stopped_graph,
                                  count_from_stopped_prefix, decode_stopped_certificate,
                                  evaluate_stopped_circuit, stopped_prefix_graph)
from snaperz import reference_count


def audit():
    results, oracle_sweeps, oracle_gates = [], 0, 0
    references = {}
    cases = [(1, 0)]+[(n, cut) for n in range(2, 9) for cut in range(1, n)]
    cases += [(12, 11), (16, 15), (20, 19)]
    for width, cut in cases:
        result = count_from_stopped_prefix(width, cut, max_circuit_nodes=20000,
                                           max_suffix_products=1000000)
        if result["status"] == "complete":
            if width not in references:
                references[width] = reference_count(width)
                oracle_sweeps += references[width]["period"]
                oracle_gates += references[width]["period"]*(width-1)
            assert all(result[key] == value for key, value in references[width].items())
            if width > 1:
                graph = result["construction"]["prefix_graph"]
                assert graph["kept_prefix_states"]*result["contraction"]["suffix_states"] >= result["period"]+1
                if cut == width-1:
                    assert graph["kept_prefix_states"] == result["period"]+1
        else:
            assert result["status"] == "circuit_budget"
            assert "period" not in result
        results.append(result)

    graph = stopped_prefix_graph(4, 2)
    horizon_controls = []
    for horizon in (1, 5, 6, 7, 12, 1000000):
        certificate = compile_stopped_graph(graph, horizon)
        assert isinstance(certificate, StoppedCertificate)
        contraction = evaluate_stopped_circuit(certificate.circuit, certificate.root, 2, horizon)
        decoded = decode_stopped_certificate(certificate, contraction)
        if horizon < 6:
            assert decoded["status"] == "no_return_by_horizon"
        else:
            assert (decoded["period"], decoded["epsilon"], decoded["pulses"]) == (6, 1, 9)
        horizon_controls.append({"decoded": decoded, "construction": certificate.summary(),
                                 "contraction": contraction})

    here = Path(__file__).resolve().parent
    names = ("root_return_circuits.py", "root_return_audit.py", "symbolic_suffix_counting.py", "snaperz.py")
    return {"description": "One stopped-prefix contraction recovers the primitive clock and parity",
            "baseline_profiles": results,
            "completed_profiles": sum(result["status"] == "complete" for result in results),
            "incomplete_profiles": sum(result["status"] != "complete" for result in results),
            "independent_validation_sweeps": oracle_sweeps,
            "independent_validation_gates": oracle_gates,
            "horizon_controls": horizon_controls,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "The baseline enumerates an explicit uniform controlled-prefix automaton",
                "Every enumerated prefix state and every circuit node is charged",
                "With a one-cell suffix the prefix enumeration has exactly p_n+1 states",
                "Completed outputs do not establish a subexponential construction bound",
                "Capped constructions are incomplete and do not report periods",
                "Generic circuit evaluation returns residues; decoding requires the stopped-prefix certificate",
                "The remaining target is a small proved horizon-specific circuit constructor",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
