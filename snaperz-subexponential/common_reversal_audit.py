"""Exact finite audits for the all-width common-reversal theorem."""

from collections import deque
import hashlib
from itertools import permutations
import json
from pathlib import Path

from common_reversal import common_reversors, inverse_permutation, reversal_certificate
from cut_reflection import reflection
from snaperz import states, sweep


def local(state, index, inverse=False):
    """Independent literal pair rule, also used to count audit gate work."""
    result = list(state)
    a, b = result[index:index+2]
    if a:
        if inverse:
            result[index:index+2] = (1, a-1) if b == 0 else (a+1, b-1)
        else:
            result[index:index+2] = (b+1, 0) if a == 1 else (a-1, b+1)
    return tuple(result)


def tail(state, inverse=False):
    indices = range(len(state)-2, 0, -1) if inverse else range(1, len(state)-1)
    for index in indices:
        state = local(state, index, inverse)
    return state


def direct_certificate_controls(max_width=128):
    fixed_checks = square_checks = gate_calls = 0
    for width in range(3, max_width+1):
        cycle = [(width-b, b)+(0,)*(width-2) for b in range(width)]
        for name in ("gate_tail", "adjacent_gates"):
            action = tail if name == "gate_tail" else lambda s: local(s, 1)
            per_call = width-2 if name == "gate_tail" else 1
            fixed = []
            for b, state in enumerate(cycle):
                assert local(state, 0) == cycle[(b+1) % width]
                gate_calls += 1
                if action(state) == state:
                    fixed.append(b)
                gate_calls += per_call
                fixed_checks += 1
            assert fixed == [0, 1]
            cert = reversal_certificate(width, name)
            if width >= 4:
                witness = cycle[2]
                target = cycle[-1]
                assert action(action(witness)) == witness
                after = action(action(target))
                assert after != target
                expected = tuple(cert["image_after_square_prefix"]) + (0,) * cert["image_after_square_zero_tail"]
                assert after == expected
                assert cert["forced_witness_image_index"] == width-1
                square_checks += 2
                gate_calls += 4 * per_call
    huge = [reversal_certificate(10**100, name) for name in ("sweep_tail", "gate_tail", "adjacent_gates")]
    assert all(r["same_domain_reversal_excluded"] and not r["canonical_period_computed"] for r in huge)
    return dict(maximum_width=max_width, fixed_point_checks=fixed_checks,
                square_checks=square_checks, literal_gate_calls=gate_calls,
                compact_large_width_controls=huge)


def action_tables(width):
    domain = tuple(states(width))
    index = {x: i for i, x in enumerate(domain)}
    g = tuple(index[local(x, 0)] for x in domain)
    p = tuple(index[tail(x)] for x in domain)
    a = tuple(index[sweep(x)] for x in domain)
    assert all(a[i] == p[g[i]] for i in range(len(domain)))
    return domain, index[(width,)+(0,)*(width-1)], g, p, a


def restrict_component(perms, root):
    """Charge a literal component; it is never a large-width constructor."""
    reached, queue = {root}, deque([root])
    while queue:
        x = queue.popleft()
        for p in perms:
            if p[x] not in reached:
                reached.add(p[x])
                queue.append(p[x])
    points = tuple(sorted(reached))
    index = {x: i for i, x in enumerate(points)}
    restricted = tuple(tuple(index[p[x]] for x in points) for p in perms)
    return restricted, index[root], points


def exhaustive_action_controls(max_width=8):
    rows, domain_states, table_entries = [], 0, 0
    for width in range(2, max_width+1):
        domain, root, g, p, a = action_tables(width)
        domain_states += len(domain)
        table_entries += 3 * len(domain)
        actions = [("sweep_tail", (a, p), root), ("gate_tail", (g, p), root)]
        if width >= 3:
            index = {x: i for i, x in enumerate(domain)}
            next_gate = tuple(index[local(x, 1)] for x in domain)
            table_entries += len(domain)
            restricted, local_root, points = restrict_component((g, next_gate), root)
            # A global common reversor must preserve the unique maximal
            # g-cycle, hence its generated component. This restriction is
            # sufficient for the local-pair nonexistence check.
            assert all(index[(width-b, b)+(0,)*(width-2)] in points for b in range(width))
            actions.append(("adjacent_gates", restricted, local_root))
        for name, generators, start in actions:
            result = common_reversors(generators, start)
            expected = 2 if width == 2 else 1 if width == 3 else 0
            assert len(result["reversors"]) == expected
            assert sum(c[start] == start for c in result["reversors"]) == (1 if width == 2 else 0)
            for c in result["reversors"]:
                for u in generators:
                    inv = inverse_permutation(u)
                    assert all(c[u[x]] == inv[c[x]] for x in range(len(c)))
            rows.append(dict(width=width, interface=name, reversors_found=expected,
                             statistics=result["statistics"]))
    return dict(catalan_states_constructed=domain_states,
                primitive_table_entries_constructed=table_entries, actions=rows)


def brute_force_search_control():
    """Compare graph propagation with all bijections of four points."""
    first = (1, 2, 3, 0)
    checked = 0
    for second in permutations(range(4)):
        inv_first, inv_second = inverse_permutation(first), inverse_permutation(second)
        expected = []
        for c in permutations(range(4)):
            checked += 1
            if all(c[first[x]] == inv_first[c[x]] and c[second[x]] == inv_second[c[x]] for x in range(4)):
                expected.append(c)
        actual = common_reversors((first, second))["reversors"]
        assert set(actual) == set(expected)
    return dict(transitive_actions=24, candidate_bijections_checked=checked)


def reversal_scope_controls(max_width=8):
    single_checks = doubled_checks = correction_checks = literal_gates = 0
    nonzero_corrections = 0
    for width in range(2, max_width+1):
        for initial in states(width):
            reverse = reflection(initial)
            assert reflection(reverse) == initial
            assert reflection(sweep(initial)) == _inverse_sweep(reverse)
            single_checks += 1
            for action, inverse in ((sweep, _inverse_sweep), (tail, lambda x: tail(x, True))):
                for orientation in (-1, 1):
                    # J U_tilde J and U_tilde^-1 both act with the opposite
                    # branch, and return to the original orientation.
                    value = (initial, orientation)
                    def lift(point):
                        x, s = point
                        return (action(x) if s == 1 else inverse(x), s)
                    def flip(point):
                        return point[0], -point[1]
                    transformed = flip(lift(flip(value)))
                    expected = (inverse(initial) if orientation == 1 else action(initial), orientation)
                    assert transformed == expected
                    assert transformed[1] == orientation
                    assert flip(value)[1] != orientation
                    doubled_checks += 1
            # Explicit excursions include nonzero parity endpoint corrections.
            for duration in (1, 2, 5):
                x, forward_visits = initial, 0
                for _ in range(duration):
                    forward_visits += x[-1]
                    x = sweep(x)
                    literal_gates += width-1
                endpoint, backward_visits = x, 0
                for _ in range(duration):
                    backward_visits += x[-1]
                    x = _inverse_sweep(x)
                    literal_gates += width-1
                assert x == initial
                correction = endpoint[-1]-initial[-1]
                assert backward_visits == forward_visits+correction
                nonzero_corrections += correction != 0
                correction_checks += 1
    assert nonzero_corrections
    return dict(single_sweep_reversor_checks=single_checks,
                two_copy_reversor_checks=doubled_checks,
                reversed_excursion_checks=correction_checks,
                nonzero_endpoint_corrections=nonzero_corrections,
                excursion_literal_gate_calls=literal_gates,
                physical_durations=(1, 2, 5))


def _inverse_sweep(state):
    for index in range(len(state)-2, -1, -1):
        state = local(state, index, True)
    return state


def audit():
    here = Path(__file__).resolve().parent
    sources = ("common_reversal.py", "common_reversal_audit.py", "test_common_reversal.py",
               "common-reversal-obstruction.md", "snaperz.py", "cut_reflection.py")
    return dict(
        theorem_scope="No same-domain bijection simultaneously reverses full and tail sweeps, or the first two local gates, at any width >=4.",
        direct_certificates=direct_certificate_controls(),
        exhaustive_actions=exhaustive_action_controls(),
        brute_force_control=brute_force_search_control(),
        scope_controls=reversal_scope_controls(),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            "The compact certificate computes no canonical period; explicit small-domain audit tables include all cycles.",
            "One-map, parameter-dependent, and canonical-only transformations remain outside the theorem.",
            "Two-copy reversible extensions are possible and are checked explicitly.",
            "No accelerated canonical return or subexponential counter is constructed."])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
