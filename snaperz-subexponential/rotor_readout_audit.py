"""Reproduce harmonic readout bounds and the isolated mass-gate construction."""

import hashlib
import itertools
import json
from pathlib import Path

from arrival_threshold import SwitchGraph
from rotor_period import recurrent_call_period
from rotor_readout_obstruction import (affine_witness_bound, finite_read_tree, harmonic_budget, pair_reset_count,
                                       run_invocations, universal_mass_gate)
from snaperz import sweep


def graph_audit(max_switches=3):
    records = []
    for R in range(1, max_switches+1):
        totals = {"switches": R, "graphs": 0, "initial_memories": 0,
                  "completed_runs": 0, "nonterminating_next_invocations": 0,
                  "completed_invocations": 0, "rotor_steps": 0,
                  "harmonic_elimination_updates": 0, "prefix_identities_checked": 0,
                  "count_spread_checks": 0, "maximum_observed_count_spread": 0}
        H = 2*R+3
        entries = tuple(t % R for t in range(H))
        for edges in itertools.product(range(-2, R), repeat=2*R):
            graph = SwitchGraph(edges[:R], edges[R:])
            certificate = harmonic_budget(graph)
            totals["graphs"] += 1
            totals["harmonic_elimination_updates"] += certificate.elimination_updates
            counts = {}
            for initial in range(1 << R):
                result = run_invocations(graph, initial, entries)
                assert result["status"] != "inconclusive"
                assert certificate.identity_residual(initial, result["phase_after_completed"],
                                                       result["entries_completed"], result["exits"]) == 0
                totals["initial_memories"] += 1
                totals["prefix_identities_checked"] += 1
                totals["completed_runs"] += result["status"] == "complete"
                totals["nonterminating_next_invocations"] += result["status"] == "nonterminating"
                totals["completed_invocations"] += result["completed_invocations"]
                totals["rotor_steps"] += result["rotor_steps"]
                counts.setdefault(result["completed_invocations"], []).append(result["exits"].count(-2))
            for observed in counts.values():
                spread = max(observed)-min(observed)
                assert spread <= 2*certificate.variation <= R
                totals["count_spread_checks"] += 1
                totals["maximum_observed_count_spread"] = max(totals["maximum_observed_count_spread"], spread)
        totals["requested_invocations_per_memory"] = H
        totals["entry_schedule"] = list(entries)
        records.append(totals)
    return records


def audit():
    small_graphs = graph_audit()
    read_trees = []
    for H in (1, 2, 4, 8, 16, 32, 64):
        rows = []
        for bit in (0, 1):
            construction = finite_read_tree(H, bit)
            graph, initial = construction["graph"], construction["phase"]
            certificate = harmonic_budget(graph)
            first = run_invocations(graph, initial, (0,)*H)
            second = run_invocations(graph, first["phase_after_completed"], (0,)*H)
            expected = -2 if bit else -1
            assert first["exits"] == [expected]*H
            assert second["exits"] == [-3-expected]*H
            assert certificate.identity_residual(initial, first["phase_after_completed"],
                                                   first["entries_completed"], first["exits"]) == 0
            label = construction["label_switch"]
            assert (first["phase_after_completed"] >> label) & 1 == bit
            assert 2*certificate.variation == H
            rows.append({"logical_bit": bit, "first_epoch_selected_exits": first["exits"].count(-2),
                         "second_epoch_selected_exits": second["exits"].count(-2),
                         "rotor_steps": first["rotor_steps"]+second["rotor_steps"],
                         "harmonic_elimination_updates": certificate.elimination_updates,
                         "fixed_logical_label_preserved": True})
        read_trees.append({"horizon": H, "switches": len(graph.even),
                           "twice_harmonic_variation": str(2*certificate.variation),
                           "first_epoch_count_difference": H, "runs": rows})

    gates = []
    for B in (2, 3, 4, 8, 16, 32, 64, 128, 256):
        gate = universal_mass_gate(B)
        k = len(gate.core.weights)
        reachable, pending = set(), [gate.graph.start]
        while pending:
            v = pending.pop()
            if v < 0 or v in reachable:
                continue
            reachable.add(v)
            pending.extend((gate.graph.even[v], gate.graph.odd[v]))
        assert len(reachable) == k == (gate.common_period-1).bit_length()
        independent_period = recurrent_call_period(gate.graph) if B <= 16 else None
        if independent_period is not None:
            assert independent_period == gate.common_period
        masses = sorted(set(range(2, min(B, 8)+1)) | {max(2, B//2), B})
        initializations = calls = steps = decodes = 0
        for mass in masses:
            for a in sorted({1, max(1, mass//2), mass}):
                pair = (a, mass-a)
                phase = gate.encode(*pair)
                assert gate.decode(phase) == pair
                initializations += 1
                decodes += 1
                for _ in range(2*mass+1):
                    before_label = phase >> k
                    pair = sweep(pair)
                    result = run_invocations(gate.graph, phase, (0,), max_steps=1000000)
                    assert result["status"] == "complete" and result["exits"] == [-1]
                    phase = result["phase_after_completed"]
                    assert gate.decode(phase) == pair
                    assert phase >> k == before_label
                    calls += 1
                    decodes += 1
                    steps += result["rotor_steps"]
        gates.append({"mass_bound": B, "common_period": gate.common_period,
                      "reachable_switches": k, "static_label_switches": gate.label_bits,
                      "total_switches": len(gate.graph.even),
                      "matched_reachable_switch_lower_bound": (gate.common_period-1).bit_length(),
                      "lcm_updates": B-1, "explicit_weight_bits": sum(abs(w).bit_length()+1 for w in gate.core.weights),
                      "sampled_masses": masses, "initializations": initializations,
                      "initializer_weight_inspections": 2*k*initializations,
                      "literal_pair_gate_checks": calls, "rotor_invocations": calls,
                      "rotor_steps": steps, "decoder_weight_inspections": k*decodes,
                      "independent_recurrent_period": independent_period,
                      "branch_exit_available": False, "neighbor_update_protocol_available": False})

    horizons = []
    for R in (1, 2, 3, 10, 100, 10000, 1000000):
        H = 6*(R+1)
        first, second = pair_reset_count(H, 2), pair_reset_count(H, 3)
        assert first-second == R+1
        horizons.append({"switch_budget": R, "forbidden_common_call_horizon": H,
                         "mass_two_resets": first, "mass_three_resets": second,
                         "count_difference": first-second, "rotor_steps": 0,
                         "scope": "all graphs with this switch budget and the specified reusable exit interface"})

    amplification = []
    witnesses = (
        ("AND", (1, -1, -1, 1), ((0, 0), (1, 0), (0, 1), (1, 1)), (0, 0, 0, 1)),
        ("positive_Snaperz_left", (1, -2, 1), ((1, 1), (2, 1), (3, 1)), (2, 1, 2)),
        ("Snaperz_left_including_zero", (1, -2, 1), ((0, 1), (1, 1), (2, 1)), (0, 2, 1)))
    for name, coeff, inputs, outputs in witnesses:
        if name != "AND":
            assert tuple(sweep(x)[0] for x in inputs) == outputs
        for scale in (1, 2, 16, 1000000, 1 << 64, 1 << 256):
            amplification.append({"operation": name, "scale": scale,
                                   "logical_inputs": inputs, "unscaled_outputs": outputs,
                                   "fixed_initial_memory": affine_witness_bound(coeff, inputs, outputs, scale=scale),
                                   "arbitrary_initial_memory": affine_witness_bound(coeff, inputs, outputs, scale=scale,
                                                                                    fixed_initial_memory=False),
                                   "rotor_steps": 0,
                                   "claim": "all-graph lower bound conditional on affine input tokens and amplified literal output counts"})

    canonical_amplification = []
    for n in (3, 4, 16, 64, 256):
        root = (n,)+(0,)*(n-1)
        following = (n-1, 1)+(0,)*(n-2)
        previous = (1, n-1)+(0,)*(n-2)
        after = tuple(sweep(x) for x in (root, following, previous))
        assert after[0] == following and after[2] == root
        outputs = tuple(x[0] for x in after)
        assert outputs == (n-1, n-2, n)
        cases = []
        for Q in (1, 1 << n):
            cases.append({"scale": Q,
                          "fixed_initial_memory": affine_witness_bound((n-2, -(n-1), 1),
                                                                       (root, following, previous), outputs, scale=Q),
                          "arbitrary_initial_memory": affine_witness_bound((n-2, -(n-1), 1),
                                                                           (root, following, previous), outputs,
                                                                           scale=Q, fixed_initial_memory=False)})
        canonical_amplification.append({"width": n, "canonical_membership_proof": "A(R)=U and A(V)=R",
                                        "constructed_coordinates": 3*n,
                                        "reference_sweeps": 3, "reference_pair_gates": 3*(n-1),
                                        "coefficient_norm": 2*(n-1), "unscaled_output_contrast": n,
                                        "cases": cases, "canonical_period_computed": False})

    here = Path(__file__).resolve().parent
    names = ("rotor_readout_obstruction.py", "rotor_readout_audit.py", "test_rotor_readout_obstruction.py",
             "rotor_pair.py", "rotor_period.py", "arrival_threshold.py", "snaperz.py")
    return {"scope": "Finite rotor readout obstruction and matching isolated mass-gate upper bound",
            "primary_reference": "https://arxiv.org/abs/0904.4507v3",
            "reference_scope": "standard harmonic rotor potential; interface consequences derived separately",
            "small_graph_audit": small_graphs, "finite_read_controls": read_trees,
            "universal_isolated_mass_gates": gates, "all_graph_branch_horizon_exclusions": horizons,
            "affine_token_amplification_bounds": amplification,
            "canonical_only_sweep_amplification": canonical_amplification,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "No shared-occupancy update protocol or Snaperz-to-ARRIVAL reduction is supplied",
                "Arithmetic decoding of the isolated gadget is not a rotor read operation",
                "Exit labels, common graph, and equal input multiplicities are essential",
                "Internal edge counts and arbitrary nonlinear token encodings are outside the stated bounds",
                "The affine token theorem requires literal amplified outputs, not general arithmetic decoding",
                "Canonical schedules need not satisfy the isolated-call promise",
                "No canonical-period growth theorem or unrestricted counting lower bound follows",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
