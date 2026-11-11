"""Charged finite checks for the uniform support-factor obstruction.

Enumerating Catalan states and classifying their erasure graphs is only an
audit, not a counting algorithm or part of the linear-time constructor.
"""

from collections import deque
from itertools import accumulate, product
import json
from math import gcd
from pathlib import Path

from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep
from support_factor_obstruction import (JOINT_SUPPORT_PREFIXES,
                                       controlled_completion, forcing_witnesses,
                                       leading_run, support)
from template_synthesis import prefix_color


def joint_color_zero(state):
    return prefix_color(state[:3]) == second_color(state) == 0


def graph_certificate(edges):
    """Check strong connectivity and compute the gcd of directed cycle lengths.

    In a strongly connected graph this gcd is gcd(d(u)+1-d(v)) over its
    edges, for any directed distances d from a fixed root. A permutation
    factor of the support graph must be a cycle whose length divides it.
    """
    if not edges:
        raise ValueError("a nonempty directed graph is required")
    reverse = {u: set() for u in edges}
    for u, targets in edges.items():
        for v in targets:
            if v not in edges:
                raise ValueError("edge target missing from vertex set")
            reverse[v].add(u)
    root = next(iter(edges))

    def distances(graph):
        result, queue = {root: 0}, deque([root])
        while queue:
            u = queue.popleft()
            for v in graph[u]:
                if v not in result:
                    result[v] = result[u] + 1
                    queue.append(v)
        return result

    forward = distances(edges)
    if len(forward) != len(edges) or len(distances(reverse)) != len(edges):
        raise ValueError("support graph is not strongly connected")
    period = 0
    for u, targets in edges.items():
        for v in targets:
            period = gcd(period, forward[u] + 1 - forward[v])
    return {"support_masks": len(edges), "distinct_support_edges": sum(map(len, edges.values())),
            "strongly_connected": True, "cycle_length_gcd": period}


def completion_audit(max_width=12):
    classifier = ErasureClassifier()
    rows, steps, gates = [], 0, 0
    for n in range(1, max_width + 1):
        count = joint = step_count = 0
        for tail in product((0, 1), repeat=n - 1):
            mask = (1,) + tail
            state = controlled_completion(mask)
            assert support(state) == mask and sum(state) == n
            assert all(total >= i for i, total in enumerate(accumulate(state), 1))
            assert classifier.classify(state)[0] == 0
            if n >= 4:
                colored = mask[:4] in JOINT_SUPPORT_PREFIXES
                assert joint_color_zero(state) == colored
                joint += colored
            if leading_run(mask) < n:
                after = sweep(state)
                steps += 1
                step_count += 1
                gates += n - 1
                assert leading_run(after) == leading_run(mask) + 1
                if n >= 4 and colored:
                    assert joint_color_zero(after)
                    assert support(after)[:4] in JOINT_SUPPORT_PREFIXES
            count += 1
        assert count == 2**(n - 1)
        assert n < 4 or joint == 5 * 2**(n - 4)
        rows.append({"width": n, "completions": count, "controlled_edges_checked": step_count,
                     "joint_color_completions": joint if n >= 4 else None})
    return {"widths": rows, "construction_coordinates": sum(r['width'] * r['completions'] for r in rows),
            "one_step_sweeps": steps, "one_step_gate_evaluations": gates,
            "independent_erasure_work": classifier.statistics()}


def finite_domain_audit(max_width=12):
    classifier = ErasureClassifier()
    rows, steps, gates, enumerated = [], 0, 0, 0
    for n in range(1, max_width + 1):
        erodible_graph, joint_graph = {}, {}
        counts = {"catalan": 0, "erodible": 0, "joint_erodible": 0}
        for state in states(n):
            counts['catalan'] += 1
            enumerated += 1
            if classifier.classify(state)[0] != 0:
                continue
            after = sweep(state)
            steps += 1
            gates += n - 1
            assert classifier.classify(after)[0] == 0
            a, b = support(state), support(after)
            erodible_graph.setdefault(a, set()).add(b)
            counts['erodible'] += 1
            if n >= 4 and joint_color_zero(state):
                assert joint_color_zero(after)
                joint_graph.setdefault(a, set()).add(b)
                counts['joint_erodible'] += 1
        certificate = graph_certificate(erodible_graph)
        assert certificate['support_masks'] == 2**(n - 1)
        assert certificate['cycle_length_gcd'] == (2 if n == 2 else 1)
        joint = graph_certificate(joint_graph) if n >= 4 else None
        if joint is not None:
            assert joint['support_masks'] == 5 * 2**(n - 4)
            assert joint['cycle_length_gcd'] == (2 if n == 4 else 1)
        rows.append({"width": n, "state_counts": counts, "erodible_graph": certificate,
                     "joint_erodible_graph": joint})
    return {"widths": rows, "catalan_states_enumerated": enumerated,
            "one_step_sweeps": steps, "one_step_gate_evaluations": gates,
            "erasure_classification_work": classifier.statistics()}


def audit(max_width=12):
    forcing = []
    for n in (5, 12, 100, 1000):
        a, b = forcing_witnesses(n, joint_colors=True)
        assert joint_color_zero(a) and joint_color_zero(b)
        row = {"width": n, "source_leading_runs": [leading_run(a), leading_run(b)],
               "target_leading_runs": [leading_run(sweep(a)), leading_run(sweep(b))],
               "one_step_sweeps": 2, "one_step_gate_evaluations": 2 * (n - 1)}
        assert row['source_leading_runs'] == [2, 5]
        assert row['target_leading_runs'] == [1, 1]
        forcing.append(row)
    return {"theorem": "Exact autonomous support-only factors are constant on E_n for n>=3 and on D_n for n>=5.",
            "controlled_completions": completion_audit(max_width),
            "actual_domain_graphs": finite_domain_audit(max_width),
            "joint_forcing_witnesses": forcing,
            "scope": ["arbitrary encoding and latent update, with no linearity or dimension assumptions",
                      "controlled support paths resample occupancies; they are not physical trajectories",
                      "canonical-only factors, static clock predictors, and occupancy/history models are not excluded",
                      "finite enumeration is verification work, not a fast counting method"]}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--max-width', type=int, default=12)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_width), indent=2) + '\n')
