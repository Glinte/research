"""Contrast exact canonical projections with memoryless completion closure."""

import hashlib
import json

from mass_prefix import composition_path, project, root_closure
from snaperz import catalan_number, sweep


def cycle_index(domain):
    index, lengths = {}, []
    for state in domain:
        if state in index:
            continue
        label, current, length = len(lengths), state, 0
        while current not in index:
            index[current] = label
            current = sweep(current)
            length += 1
        assert current == state
        lengths.append(length)
    assert len(index) == len(domain)
    return index, lengths


def canonical_projection(retained, physical_width, index):
    root = (physical_width,) + (0,) * (physical_width - 1)
    current, period, projected, labels = root, 0, set(), set()
    while True:
        smaller = project(current, retained)
        assert smaller in index
        projected.add(smaller)
        labels.add(index[smaller])
        current = sweep(current)
        period += 1
        if current == root:
            break
    return {"retained": retained, "physical_width": physical_width,
            "period": period, "literal_physical_sweeps": period,
            "distinct_projected_states": len(projected),
            "distinct_smaller_cycles_visited": len(labels)}


def audit():
    closures, projections = [], []
    cycle_sweeps = 0
    for retained in range(1, 12):
        result = root_closure(retained)
        assert result["status"] == "closed"
        domain = result.pop("states")
        index, lengths = cycle_index(domain)
        cycle_sweeps += len(domain)
        result.update(catalan_states=catalan_number(retained),
                      reachable_states=len(domain), smaller_cycles=len(lengths),
                      largest_smaller_cycle=max(lengths),
                      states_sha256=hashlib.sha256(repr(domain).encode()).hexdigest())
        closures.append(result)
        if retained in (4, 6, 8, 10):
            for multiple in (2, 3):
                projections.append(canonical_projection(retained, multiple * retained, index))
    parts = (1, 2) * 42 + (1,)
    path = composition_path(parts)
    assert path["width"] == 128
    sample = {"retained": path["width"], "parts": parts,
              "controls": path["controls"], "endpoint": path["endpoint"],
              "steps": len(path["controls"]), "family_size": 2**126,
              "path_sha256": hashlib.sha256(repr(path["states"]).encode()).hexdigest()}
    refused = root_closure(128, state_budget=10**6)
    assert refused["status"] == "state_budget_lower_bound"
    refused.pop("states")
    return {
        "scope": "unconditional explicit-interface size bound; no canonical period growth bound",
        "closed_graphs": closures, "canonical_projections": projections,
        "constructive_large_width_sample": sample, "a_priori_budget_refusal": refused,
        "work": {
            "closure_state_expansions": sum(row["state_expansions"] for row in closures),
            "closure_gate_evaluations": sum(row["gate_evaluations"] for row in closures),
            "smaller_cycle_decomposition_sweeps": cycle_sweeps,
            "smaller_cycle_decomposition_gates": sum((row["width"] - 1) * row["reachable_states"]
                                                       for row in closures),
            "canonical_physical_sweeps": sum(row["literal_physical_sweeps"] for row in projections),
            "canonical_physical_gates": sum((row["physical_width"] - 1) * row["period"]
                                              for row in projections),
            "large_sample_explicit_steps": sample["steps"],
        },
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
