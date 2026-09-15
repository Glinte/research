"""Reproduce the guard, direction, parameter, and driven-front experiments."""

import json
from time import perf_counter

from exploratory_leads import (
    GateTables, driven_inverse_front, explicit_cycle, family_cycle,
    mixed_sweep, order_audit, reduced_negative_family_count, signed_family_step,
    subset_atlas,
)
from arithmetic_return_family import work_ledger


def emit(record):
    print(json.dumps(record, sort_keys=True), flush=True)


def main():
    for width in range(3, 11):
        start = perf_counter()
        tables = GateTables(width)
        for kind in ("guards", "directions"):
            emit(subset_atlas(tables, kind))
        emit(order_audit(tables))
        emit({"kind": "atlas_construction", "width": width,
              "seconds_including_atlases": perf_counter() - start,
              "statistics": tables.statistics})

    for width in (11, 12, 14, 16):
        root = (width,) + (0,) * (width - 1)
        for mode, positions in (("single_left_guard", (1,)),
                                ("single_right_guard", (width - 2,)),
                                ("reverse_first_interior", (1,)),
                                ("alternating_directions", tuple(range(1, width - 1, 2)))):
            action = (lambda x, ps=positions: mixed_sweep(x, guards=ps)) if "guard" in mode else (
                lambda x, ps=positions: mixed_sweep(x, inverses=ps))
            result = explicit_cycle(action, root, max_steps=100000)
            count = result.get("period", result.get("executed_steps"))
            result.update({"kind": "larger_modified_map", "width": width,
                           "mode": mode, "positions": positions,
                           "gate_evaluations": count * (width - 1)})
            emit(result)

    pairs = ((0, 0), (0, 1), (1, 0), (3, 0), (1, 1), (-1, 1), (1, -1), (0, -2))
    for width in range(2, 33):
        for d, q in pairs:
            result = family_cycle(width, d, q)
            result["kind"] = "family_parameter_scan"
            emit(result)

    for width, d, amount in ((3, 4, 2), (64, 64, 56), (100, 100, 90),
                              (100, 2**100, 90),
                              (1000000, 10**80 + 31, 999992)):
        result = reduced_negative_family_count(width, d, amount)
        if width <= 100 and d <= 1000:
            root = (width,) + (0,) * (width - 1)
            state, duration, work = root, 0, work_ledger()
            for steps in range(1, 10001):
                duration += state[0] + d - amount
                state = signed_family_step(state, d, -amount, work)
                if state == root:
                    break
            else:
                raise AssertionError("literal modified-family control exceeded its budget")
            assert duration == result["weighted_root_period"]
            assert steps == result["statistics"]["family_states_visited"]
            result["full_width_verification"] = {
                "period_and_weight_agree": True, "family_steps": steps,
                "gate_evaluations": work["gate_evaluations"]}
        emit(result)

    for d, q in ((0, 2), (4, -2)):
        result = family_cycle(3, d, q)
        result["kind"] = "parameter_reflection_counterexample"
        emit(result)

    emit(driven_inverse_front(10000))


if __name__ == "__main__":
    main()
