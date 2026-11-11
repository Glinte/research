"""Charged independent replay for the explicit cap-four wave family."""

import hashlib
import json
from math import lcm
from pathlib import Path

from bounded_four_wave import (wave_period, wave_state, recognize_roots,
                               consecutive_family, embed_permutation)
from scalar_counter import _advance


def independent_root(width):
    k = width-1
    if k == 4:
        return (3, 2, 0, 0, 0)
    repeats, ending = divmod(k-5, 3)
    tails = ((1, 0), (1, 1, 0), (1, 2, 0, 0))
    return (3, 2, 0)+(1, 2, 0)*repeats+tails[ending]+(0,)


def one_wave(width, target_time):
    root = independent_root(width)
    period = 3*width-8
    assert wave_period(width) == period
    state = list(root)
    four_phases, endpoint = [], None
    for t in range(period):
        if t == target_time % period:
            endpoint = tuple(state)
        assert wave_state(width, t) == tuple(state)
        assert state[-1] == 0 and max(state) <= 4
        if max(state) == 4:
            four_phases.append(t)
        _advance(state)
        assert (tuple(state) == root) == (t == period-1)
    assert four_phases == [period-1]
    assert wave_state(width, target_time) == endpoint
    return dict(width=width, primitive_period=period,
                occupancy_four_phases=four_phases,
                terminal_visits=0, endpoint_checks=period+1,
                independent_sweeps=period, independent_gates=period*(width-1)), endpoint


def audit():
    target = 10**1000+1234567
    widths = tuple(range(5, 129))+(503, 1000, 1002)
    records, endpoints = [], {}
    for width in widths:
        record, endpoint = one_wave(width, target)
        records.append(record)
        if width <= 104:
            endpoints[width] = endpoint

    form = consecutive_family(100)
    root = form.state_at(0)
    assert recognize_roots(root) == form
    result = form.advance(target)
    expected = tuple(a for width in range(5, 105) for a in endpoints[width])
    assert result['endpoint'] == expected
    assert form.period == lcm(*(r['primitive_period'] for r in records if r['width'] <= 104))
    state = list(expected)
    _advance(state)
    assert tuple(state) == form.state_at(target+1)

    family_bounds = []
    for blocks in (1, 2, 4, 8, 16, 32, 64, 100):
        family = consecutive_family(blocks)
        r = (3*blocks+4)//2
        small_lcm = lcm(*range(1, r+1))
        while small_lcm % 3 == 0:
            small_lcm //= 3
        assert (4*family.period) % small_lcm == 0
        assert 4*r*(r+1)*family.period >= 2**r
        family_bounds.append(dict(
            blocks=blocks, width=family.width, period=family.period,
            period_bits=family.period.bit_length(),
            lower_bound_numerator=2**r, lower_bound_denominator=4*r*(r+1)))

    embeddings = []
    for lengths in ((1, 3, 9, 27), (2, 4, 8, 16), (5, 7, 11, 13, 17),
                    tuple(range(1, 101))):
        order = lcm(*lengths)
        reduced = order
        while reduced % 3 == 0:
            reduced //= 3
        product = embed_permutation(lengths)
        assert product.width <= 4*sum(lengths)
        assert product.period % reduced == 0
        embeddings.append(dict(
            cycle_lengths=lengths, degree=sum(lengths), input_order=order,
            order_without_power_of_three=reduced, output_blocks=product.blocks,
            output_width=product.width, output_period=product.period,
            literal_sweeps=0))

    here = Path(__file__).resolve().parent
    sources = ('bounded_four_wave.py', 'bounded_four_wave_audit.py',
               'test_bounded_four_wave.py', 'bounded_three.py',
               'snaperz.py', 'scalar_counter.py')
    return dict(
        component_controls=records,
        large_product=dict(
            blocks=100, width=form.width, primitive_period=form.period,
            period_bits=form.period.bit_length(),
            duration_expression='10**1000+1234567', duration_bits=target.bit_length(),
            endpoint_sha256=hashlib.sha256(bytes(expected)).hexdigest(),
            terminal_visits=0, terminal_parity=0,
            constructor_literal_sweeps=0, constructor_coordinate_output=form.width,
            modular_time_reductions=len(form.blocks),
            independent_component_validation_charged_above=True,
            additional_full_state_validation_sweeps=1,
            additional_full_state_validation_gates=form.width-1,
            joint_orbit_traversed=False),
        elementary_bound_controls=family_bounds,
        permutation_embedding_controls=embeddings,
        fresh_work=dict(
            component_sweeps=sum(r['independent_sweeps'] for r in records),
            component_gates=sum(r['independent_gates'] for r in records),
            component_formula_coordinate_outputs=sum(r['width']*r['endpoint_checks'] for r in records),
            joint_validation_sweeps=1, joint_validation_gates=form.width-1),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                       for name in sources},
        scope=[
            'The all-width period and endpoint identities follow from the local wave proof.',
            'Landau asymptotics are an external theorem; the wave embedding is proved here.',
            'The period upper bound applies only to products of these waves.',
            'The constructor does not enumerate its component or joint cycles.',
            'Independent component replays are validation work and are charged explicitly.',
            'Discovery catalogues through width 13, preliminary probes and unit tests are outside fresh_work.',
            'The cycles are silent and noncanonical; no general canonical counter follows.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
