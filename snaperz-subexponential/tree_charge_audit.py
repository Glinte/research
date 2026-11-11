"""Reproduce the tree-charge certificate without traversing a full period."""

import hashlib
import json
from pathlib import Path

from pair_charge_clock import BASE_HORIZON, lifted_state, phase_trade
from snaperz import states, sweep
from tree_charge_obstruction import (
    base_certificate, dyck_coordinates, grafted_dyck_coordinates,
    grafted_tree_coordinates, lifted_certificate, tree_coordinates,
)


def recursive_tree_coordinates(state):
    """Independent recursive traversal, without the production stack parser."""
    degrees = state + (0,)
    prefix, mass = [], 0
    for degree in degrees:
        prefix.append(mass)
        mass += degree
    rows, cursor = [None] * len(degrees), 0

    def visit(parent, depth):
        nonlocal cursor
        vertex = cursor
        cursor += 1
        for _ in range(degrees[vertex]):
            visit(vertex, depth + 1)
        rows[vertex] = (degrees[vertex], prefix[vertex], parent, cursor - 1, depth)

    visit(-1, 0)
    assert cursor == len(degrees)
    return tuple(rows)


def height_matched_dyck_coordinates(state):
    """Independent first-return matching, without an opening-position stack."""
    word = tuple(bit for degree in state for bit in (1,) * degree + (0,))
    heights = [0]
    for bit in word:
        heights.append(heights[-1] + (1 if bit else -1))
    partners = [None] * len(word)
    for i, bit in enumerate(word):
        if bit:
            j = next(j for j in range(i + 1, len(word)) if heights[j + 1] == heights[i])
            partners[i], partners[j] = j, i
    return tuple((bit, heights[i], partners[i]) for i, bit in enumerate(word))


def geometry_controls(max_width=8):
    counts = []
    for width in range(1, max_width + 1):
        checked = 0
        for state in states(width):
            assert tree_coordinates(state) == recursive_tree_coordinates(state)
            assert dyck_coordinates(state) == height_matched_dyck_coordinates(state)
            checked += 1
        counts.append(dict(width=width, states=checked))
    return counts


def graft_controls(max_block=5, max_tail=3):
    tails = [()] + [x for width in range(1, max_tail + 1) for x in states(width)]
    cases = coordinates = 0
    for width in range(1, max_block + 1):
        for block in states(width):
            for tail in tails:
                for copies in (1, 2, 3):
                    state = block * copies + tail
                    assert grafted_tree_coordinates(block, copies, tail) == recursive_tree_coordinates(state)
                    assert grafted_dyck_coordinates(block, copies, tail) == height_matched_dyck_coordinates(state)
                    cases += 1
                    coordinates += 3 * len(state) + 1
    return dict(cases=cases, full_geometry_coordinates_compared=coordinates)


def scope_control(history):
    depths = {t: tree_coordinates(history[t])[12][4] for t, _ in phase_trade()}
    indicator = sum(c * int(depths[t] == 5) for t, c in phase_trade())
    square = sum(c * depths[t] ** 2 for t, c in phase_trade())
    assert indicator == -19 and square == -26
    return dict(node=12, indicator_depth=5, indicator_trade_sum=indicator,
                squared_depth_trade_sum=square,
                interpretation='Nonlinear depth is outside the theorem; no phase formula or rotor update is inferred.')


def audit():
    history, base = base_certificate()
    geometries, grafts = geometry_controls(), graft_controls()
    lifts = []
    for copies in (1, 2, 4, 8):
        for remainder in (0, 1, 2):
            width = 16 * copies + remainder
            state = (1,) * width
            for t in range(BASE_HORIZON + 1):
                assert state == lifted_state(width, t, history)
                assert state[0] < width
                if t < BASE_HORIZON:
                    state = sweep(state)
            row = lifted_certificate(width, history)
            row.update(literal_sweeps=BASE_HORIZON,
                       literal_gates=(width - 1) * BASE_HORIZON,
                       root_free_states_checked=BASE_HORIZON + 1)
            lifts.append(row)
    here = Path(__file__).resolve().parent
    sources = ('tree_charge_obstruction.py', 'tree_charge_audit.py', 'test_tree_charge.py',
               'tree-charge-obstruction.md', 'pair_charge_clock.py',
               'pair_marginal_obstruction.py', 'sixteen_section.py', 'snaperz.py')
    return dict(
        scope='Additive joint tree-node and Dyck-matching descriptors cannot supply the reusable canonical rotor phase.',
        base_certificate=base, independent_geometry_controls=geometries,
        generic_graft_controls=grafts, literal_lifts=lifts,
        nonlinear_depth_outside_scope=scope_control(history),
        totals=dict(
            independent_catalan_geometry_states=sum(row['states'] for row in geometries),
            generic_graft_cases=grafts['cases'],
            literal_sweeps=base['literal_sweeps'] + sum(row['literal_sweeps'] for row in lifts),
            literal_gates=base['literal_gates'] + sum(row['literal_gates'] for row in lifts),
            descriptor_histograms=base['cancellation']['descriptor_checks'] + sum(
                row['cancellation']['descriptor_checks'] for row in lifts),
            histogram_insertions=base['cancellation']['histogram_insertions'] + sum(
                row['cancellation']['histogram_insertions'] for row in lifts),
            complete_canonical_period_traversals=0),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'The all-width theorem uses the finite certificate and the proved graft laws, not extrapolation from audited widths.',
            'The rotor conclusion assumes additive descriptor charge and autonomous clock modules called once per sweep.',
            'Joint data/control memory and nonlinear depth or multiple-node interactions remain outside this theorem.',
            'No rotor simulator, canonical period bound, or subexponential counting algorithm is constructed.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
