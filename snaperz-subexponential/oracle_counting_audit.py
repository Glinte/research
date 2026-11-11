"""Audit cone-preserving oracle adapters, not a Snaperz lower bound.

Small controls enumerate supplied two-cycle permutations. Large controls
have explicitly supplied cycle lengths and arithmetic power oracles.
Neither kind discovers an actual Snaperz period.
"""

import hashlib
from itertools import combinations, permutations
import json
from pathlib import Path

from oracle_counting import ConedCatalanOracle, catalan_parameters, membership_coupling_bound
from snaperz import states, sweep


def explicit_oracle(first, second):
    locations = {value: (cycle, i) for cycle in (first, second) for i, value in enumerate(cycle)}
    def power(exponent, value):
        cycle, i = locations[value]
        return cycle[(i + exponent) % len(cycle)]
    return power, lambda value: value in first


def add_work(total, work):
    for key, value in work.items():
        total[key] = total.get(key, 0) + value


def small_controls():
    work, cases, checks, period_set = {}, 0, 0, set()
    for period in (5, 7):
        for rest in combinations(range(1, 8), period - 1):
            outside = tuple(sorted(set(range(1, 8)) - set(rest)))
            for ordered_rest in permutations(rest):
                for ordered_outside in permutations(outside[1:]):
                    first, second = (0,) + ordered_rest, (outside[0],) + ordered_outside
                    power, member = explicit_oracle(first, second)
                    model = ConedCatalanOracle(4, 3, power, member)
                    for a, b in zip(model.cone, model.cone[1:]):
                        assert sweep(a) == b == model.power(1, a)
                    for label in range(8):
                        state = model.state_from_source(label)
                        assert model.source_from_state(state) == label
                        assert model.member(state) == member(label)
                        for exponent in (0, 1, 7, 19):
                            assert model.power(exponent, state) == model.state_from_source(power(exponent, label))
                            checks += 1
                    assert model.power(period, model.root) == model.root
                    if cases == 0:
                        padding = [x for x in states(4) if model.source_from_state(x) is None]
                        assert len(padding) == 6
                        for x in padding:
                            assert not model.member(x) and model.power(10**30, x) == x
                    add_work(work, model.work)
                    period_set.add(period)
                    cases += 1
    assert cases == 6720
    return dict(source_states=8, catalan_width=4, source_arrays_constructed=cases,
                source_array_entries=8 * cases, powered_conjugacy_checks=checks,
                supplied_root_periods=sorted(period_set), work=work,
                independent_verification=dict(cone_forward_sweeps=4 * cases,
                                              cone_local_gates=12 * cases,
                                              source_power_evaluations=checks,
                                              source_membership_evaluations=8 * cases))


def large_control(width):
    parameters = catalan_parameters(width, width * width)
    size, bits = parameters['source_states'], parameters['source_label_bits']
    period, multiplier, offset = size - 1, 5, 3
    inverse_multiplier = pow(multiplier, -1, size)
    def encode(position):
        return (multiplier * position + offset) % size
    def position(label):
        return inverse_multiplier * (label - offset) % size
    def power(exponent, label):
        index = position(label)
        return encode((index + exponent) % period) if index < period else label
    def member(label):
        return position(label) < period

    model = ConedCatalanOracle(width, bits, power, member, source_root=offset)
    for a, b in zip(model.cone, model.cone[1:]):
        assert sweep(a) == b == model.power(1, a)
    for index in (0, 1, period // 2, period - 1, period):
        label = encode(index)
        state = model.state_from_source(label)
        assert model.source_from_state(state) == label
        assert model.member(state) == member(label)
        for exponent in (0, 1, period, period + 1, 10**100 + 17):
            assert model.power(exponent, state) == model.state_from_source(power(exponent, label))
    assert model.power(period, model.root) == model.root
    assert model.power(1, model.root) != model.root
    return dict(width=width, source_label_bits=bits, source_states=size,
                supplied_source_period=period, source_arrays_constructed=0,
                source_oracle='affine relabelling of an explicitly supplied (N-1)-cycle and one fixed point',
                no_snaperz_period_discovered=True, work=model.work,
                independent_verification=dict(cone_forward_sweeps=2 * model.half_cone,
                                              cone_local_gates=2 * model.half_cone * (width - 1),
                                              source_power_evaluations=25,
                                              source_membership_evaluations=5))


def main():
    here = Path(__file__).resolve().parent
    small = small_controls()
    large = [large_control(width) for width in (4, 8, 16, 32, 64, 128)]
    scales = []
    for width in (8, 16, 32, 64, 128):
        row = catalan_parameters(width, width * width)
        queries = (1 << (row['source_label_bits'] // 3)) // (width * width)
        row['illustrative_queries'] = queries
        row['coupling_bound_at_illustrative_queries'] = membership_coupling_bound(
            row['source_states'], queries, row['small_cycle_bound'], row['root_cone_states'])
        scales.append(row)
    sources = ('oracle_counting.py', 'oracle_counting_audit.py', 'test_oracle_counting.py',
               'powered-oracle-counting.md', 'interval_order.py', 'arithmetic_return_family.py', 'snaperz.py')
    result = dict(
        scope='Generic oracle-family limitation; finite controls verify adapters and do not prove actual Snaperz hardness.',
        literature=dict(author='Richard Cleve', title='The query complexity of order-finding',
                        url='https://arxiv.org/pdf/quant-ph/9911124', theorem='Theorem 2 and its distributional proof'),
        exhaustive_small_controls=small, supplied_arithmetic_controls=large, asymptotic_scales=scales,
        all_adapter_work=dict(small['work']),
        all_independent_verification_work=dict(small['independent_verification']),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    for row in large:
        add_work(result['all_adapter_work'], row['work'])
        add_work(result['all_independent_verification_work'], row['independent_verification'])
    print(json.dumps(result, indent=2, default=str))


if __name__ == '__main__':
    main()
