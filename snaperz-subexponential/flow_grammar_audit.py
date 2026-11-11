"""Reproduce the flow-word obstruction and an exact modular arithmetic escape."""

import hashlib
import json
from pathlib import Path

from flow_grammar_obstruction import construct_example, count_symbol, sweep_with_trace
from modular_pulse_filters import Pulse, check_predicate, partition_pulses
from snaperz import sweep


def row_for_bits(width, A, B):
    return (3-B, A, B, 1-A)+(1,)*(width-4)


def formula_output(width, A, B):
    return (2-B, 1+B*(1-A), A)+sweep((1-A*(1-B),)+(1,)*(width-4))


def audit():
    factors = []
    for bits in range(1, 7):
        example = construct_example(bits, anchored=False)
        word = tuple(example.coded_flow(t) for t in range(example.horizon))
        length = example.metadata["flow_factor_length"]
        count = len({word[t:t+length] for t in range(example.horizon-length)})
        assert count == example.horizon-length
        assert (count+length-2)//(length-1) == 1 << bits
        factors.append({"bits": bits, "duration": example.horizon, "factor_length": length,
                        "distinct_factors_checked": count, "flow_concatenation_lower_bound": 1 << bits,
                        "explicit_flow_symbols": example.horizon,
                        "explicit_factor_symbol_reads": (example.horizon-length)*length})
    compressed = []
    for bits in (8, 16, 32, 64, 128):
        example = construct_example(bits)
        n, a, b = example.width, 1 << bits, (1 << bits)+1
        T = a*b
        partition = partition_pulses((Pulse(a, a-1), Pulse(b, b-1)), 0, T)
        assert partition.counts == (a*(a-1), a, a-1, 1)
        # This proves the arithmetic sweep formula at all times, without scanning time.
        local = check_predicate(partition, lambda mask: formula_output(n, mask & 1, (mask >> 1) & 1)
                                == sweep(row_for_bits(n, mask & 1, (mask >> 1) & 1)))
        assert local["status"] == "accepted_exactly"
        collision = check_predicate(partition, lambda mask: mask != 3)
        assert collision["failed_times"] == 1 and collision["witness_time"] == T-1
        positions = [0, example.anchor_length-1]+[
            example.anchor_length+partition.first_time(mask) for mask in range(4)]
        for position in positions:
            state = example.row(position)
            output, pre, flows = sweep_with_trace(state)
            assert example.output(position) == output
            assert example.pre(position) == pre
            assert example.coded_flow(position) == n+flows[1]
        assert count_symbol(example.grammar, example.coordinates[0], n) == 1
        # The word is deliberately not a trajectory. Check that fact globally,
        # without ever compiling its large intermediate flow word.
        temporal = partition_pulses((Pulse(a, a-1), Pulse(b, b-1),
                                     Pulse(a, a-2), Pulse(b, b-2)), 0, T-1)
        rejected = check_predicate(temporal, lambda mask:
                                  sweep(row_for_bits(n, mask & 1, (mask >> 1) & 1))
                                  == row_for_bits(n, (mask >> 2) & 1, (mask >> 3) & 1))
        assert rejected["status"] == "rejected"
        compressed.append({"bits": bits, "width": n, "horizon": example.horizon,
                           "construction": example.metadata, "grammar_access_validation_times": positions,
                           "independent_gate_checks": len(positions)*(n-1),
                           "modular_overlay": partition.summary(), "all_time_sweep_formula_check": local,
                           "false_no_collision_claim": collision,
                           "temporal_partition": temporal.summary(), "temporal_consistency_check": rejected})
    here = Path(__file__).resolve().parent
    names = ("flow_grammar_obstruction.py", "flow_grammar_audit.py", "modular_pulse_filters.py",
             "test_flow_grammar_obstruction.py", "test_modular_pulse_filters.py",
             "annotated_circuit_obstruction.py", "coordinate_lap_certificates.py", "snaperz.py")
    return {"description": "Exponential one-gate flow grammar blowup and exact bounded-scope modular filtering",
            "explicit_factor_checks": factors, "compressed_examples": compressed,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "Rows are Catalan states, not successive canonical iterates; temporal checks reject them",
                "The lower bound excludes generic materialization of local flow SLPs, not all verification",
                "No lower bound on true canonical coordinate or flow grammars is proved",
                "Modular predicates are supplied analytically; canonical descriptions are not discovered",
                "Truth-pattern enumeration is exponential in the number of modular atoms checked jointly",
                "The exact modular engine is a local predicate filter, not a complete canonical counter",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
