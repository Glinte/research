"""Reproduce conditioned counts and keep the separate canonical probe scoped."""

import hashlib
from itertools import combinations, product
import json

from fibre_exclusions import HistoryExclusions, grid_exclusions, path_exclusions, split_matching
from mass_prefix import project
from snaperz import sweep


def independent_enumeration(length, edges):
    return sum(all(not (mask & (1 << u) and mask & (1 << v)) for u, v in edges)
               for mask in range(1 << length))


def exhaustive_graphs(length):
    pairs = tuple(combinations(range(length), 2))
    totals = dict(physical_sweeps=0, physical_gates=0,
                  projected_ordinary_gates=0, projected_partial_gates=0)
    counts, transitions = [], 0
    for flags in product((0, 1), repeat=len(pairs)):
        edges = tuple(edge for edge, chosen in zip(pairs, flags) if chosen)
        problem = HistoryExclusions(length, edges)
        literal = problem.literal_count()
        counter = problem.frontier_count()
        expected = independent_enumeration(length, edges)
        assert literal["matching_physical_completions"] == expected
        assert counter["status"] == "complete"
        assert counter["matching_physical_completions"] == expected
        counts.append(expected)
        transitions += counter["assignment_extensions"]
        for key in totals:
            totals[key] += literal["work"][key]
    return {"history_bits": length, "graphs_checked": len(counts),
            "physical_completions_checked": len(counts) * (1 << length),
            "counts_sha256": hashlib.sha256(repr(counts).encode()).hexdigest(),
            "counter_assignment_extensions": transitions, "literal_work": totals}


def fibonacci(index):
    a, b = 0, 1
    for _ in range(index):
        a, b = b, a + b
    return a


def grid_row_transfer(rows, columns):
    masks = [mask for mask in range(1 << columns) if not mask & (mask << 1)]
    current = {0: 1}
    for _ in range(rows):
        current = {mask: sum(count for previous, count in current.items() if not previous & mask)
                   for mask in masks}
    return sum(current.values())


def canonical_projection_probe(retained=12, physical_width=14):
    """A finite counterexample to the speculative two-base-cycle shortcut.

    Explore only base cycles actually hit, rather than the whole Catalan
    domain. This is a diagnostic physical lap, not an accelerated count.
    """
    root = (physical_width,) + (0,) * (physical_width - 1)
    state, elapsed, projected = root, 0, set()
    while True:
        projected.add(project(state, retained))
        state = sweep(state)
        elapsed += 1
        if state == root:
            break
    index, cycles = {}, []
    for seed in sorted(projected):
        if seed in index:
            continue
        state, orbit = seed, []
        while state not in index:
            index[state] = len(cycles)
            orbit.append(state)
            state = sweep(state)
        assert state == seed
        cycles.append({"period": len(orbit), "least_state": min(orbit),
                       "projected_states_on_cycle": len(set(orbit) & projected),
                       "cycle_sha256": hashlib.sha256(repr(orbit).encode()).hexdigest()})
    assert elapsed == 198 and len(cycles) == 6 and len(projected) == 120
    return {"scope": "finite canonical counterexample; no all-width projection stabilization theorem",
            "retained": retained, "physical_width": physical_width, "canonical_period": elapsed,
            "projected_states": len(projected), "distinct_base_cycles": len(cycles), "cycles": cycles,
            "physical_sweeps": elapsed, "physical_gates": elapsed * (physical_width - 1),
            "base_cycle_sweeps": len(index), "base_cycle_gates": len(index) * (retained - 1)}


def audit():
    exhaustive = [exhaustive_graphs(length) for length in range(1, 6)]
    paths = []
    for length in (126, 510, 1022):
        result = path_exclusions(length).frontier_count()
        assert result["matching_physical_completions"] == fibonacci(length + 2)
        paths.append(result)
    pairs = 32
    matching = split_matching(pairs)
    chronological = matching.frontier_count(max_states=4096)
    assert chronological["status"] == "state_budget"
    interleaved_order = tuple(v for i in range(pairs) for v in (i, i + pairs))
    interleaved = matching.frontier_count(interleaved_order)
    assert interleaved["matching_physical_completions"] == 3**pairs
    grids = []
    for side in (6, 8):
        result = grid_exclusions(side, side).frontier_count()
        reference = grid_row_transfer(side, side)
        assert result["matching_physical_completions"] == reference
        grids.append({"rows": side, "columns": side, "counter": result,
                      "independent_row_transfer_count": reference})
    literal_work = {key: sum(row["literal_work"][key] for row in exhaustive)
                    for key in exhaustive[0]["literal_work"]}
    return {
        "scope": "conditioned fibre counts, not canonical pulse counts",
        "conditional_barrier": {"assumption": "#ETH", "source_result": "Curticapean, Corollary 4.4",
                                "source": "https://arxiv.org/pdf/1511.02910#page=15",
                                "physical_width_for_r_graph_vertices": "2*r+2",
                                "actual_sweep_horizon": "r"},
        "exhaustive_small_graphs": exhaustive, "large_path_counters": paths,
        "same_matching_different_orders": {"pairs": pairs, "chronological": chronological,
                                          "interleaved": interleaved},
        "square_grid_counters": grids,
        "separate_canonical_projection_probe": canonical_projection_probe(),
        "work": {"exhaustive_literal_work": literal_work,
                 "exhaustive_counter_assignment_extensions": sum(row["counter_assignment_extensions"] for row in exhaustive),
                 "large_counter_assignment_extensions": sum(row["assignment_extensions"] for row in paths) +
                       chronological["assignment_extensions"] + interleaved["assignment_extensions"] +
                       sum(row["counter"]["assignment_extensions"] for row in grids),
                 "large_counter_physical_sweeps": 0,
                 "large_witness_families_enumerated": 0,
                 "canonical_laps_in_separate_probe": 1},
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
