"""Bounded, paid probes of ECO cycle reuse and the conditional contraction."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from even_peak_contraction import count, lift, step
from local_score_obstruction import sector
from mass_prefix import project
from scalar_counter import streaming_count
from snaperz import states, sweep


def lower_cycle_probe(n, lower_cap=300000, upper_cap=500000):
    if n < 2 or min(lower_cap, upper_cap) < 1:
        raise ValueError('positive caps and physical width at least two required')
    root = current = (n,)+(0,)*(n-1)
    projections, period, joins, join_scans = set(), 0, 0, 0
    # Discovery uses the upper orbit and is explicitly charged, not an oracle.
    while period < upper_cap:
        parent = project(current, n-1)
        projections.add(parent)
        last = max(i for i, a in enumerate(current) if a)
        if current[last] >= 2:
            join_scans += 1
            after_parent = sweep(parent)
            if max(i for i, a in enumerate(after_parent) if a) > last:
                joins += 1
        current = sweep(current)
        period += 1
        if current == root:
            break
    else:
        return {'width': n, 'status': 'upper_discovery_cap', 'upper_sweeps': period}
    if n % 2 == 0:
        assert len(projections) == period-1
    atlas, closed, active = set(), [], 0
    for parent in sorted(projections):
        if parent in atlas:
            continue
        current, active = parent, 0
        while current not in atlas and len(atlas) < lower_cap:
            atlas.add(current)
            current = sweep(current)
            active += 1
        if current == parent:
            closed.append(active)
            active = 0
        else:
            assert len(atlas) == lower_cap
            break
    status = 'complete' if not active and projections <= atlas else 'lower_state_cap'
    return {'width': n, 'status': status, 'canonical_period': period,
            'exceptional_ECO_edges': joins, 'distinct_projected_states': len(projections),
            'lower_states_constructed': len(atlas), 'closed_lower_cycle_lengths': sorted(closed),
            'unfinished_lower_cycle_steps': active,
            'lower_state_cap': lower_cap, 'upper_discovery_sweeps': period,
            'upper_discovery_gates': period*(n-1),
            'lower_atlas_sweeps': len(atlas), 'lower_atlas_gates': len(atlas)*(n-2),
            'additional_join_classification_sweeps': join_scans,
            'additional_join_classification_gates': join_scans*(n-2),
            'projection_cells_read': period*(n-1)}


def domain_table(n):
    if n % 2 or not 2 <= n <= 12:
        raise ValueError('full-domain audit capped at even widths two through twelve')
    groups = defaultdict(list)
    enumerated = 0
    for x in states(n):
        enumerated += 1
        if sector(x) in (0, 1):
            groups[project(x, n-1)].append(x)
    inputs = sorted(groups)
    index = {x: i for i, x in enumerate(inputs)}
    image, signs, physical_sweeps = [], [], 0
    root = (n,)+(0,)*(n-1)
    for y in inputs:
        retained = [x for x in groups[y] if x != root]
        assert retained == [lift(y)]
        target, duration, observable = step(y)
        x, observed = retained[0], 0
        for t in range(duration):
            if t:
                assert x == root
            observed += x[-1]
            x = sweep(x)
            physical_sweeps += 1
        assert x == lift(target) and observed == observable
        image.append(index[target])
        signs.append(1-2*observable)
    assert sorted(image) == list(range(len(inputs)))
    seen, cycles = set(), []
    for start in range(len(inputs)):
        if start in seen:
            continue
        current, length, sign = start, 0, 1
        while current not in seen:
            seen.add(current)
            length += 1
            sign *= signs[current]
            current = image[current]
        assert current == start
        cycles.append((length, sign))
    assert sum(length % 2 for length, _ in cycles) == 1
    # Leading determinant coefficients: all cycles, with no root-cycle selection.
    order_f = order_g = 0
    lead_f = lead_g = 1
    for length, sign in cycles:
        if sign == 1:
            order_f += 1
            lead_f *= -length
        else:
            lead_f *= 2
        if sign*(-1)**length == 1:
            order_g += 1
            lead_g *= -length
        else:
            lead_g *= 2
    sigma = order_f-order_g
    assert sigma in (-1, 1)
    ratio = Fraction(lead_f, lead_g) if sigma == 1 else Fraction(lead_g, lead_f)
    ell = -2*ratio
    assert ell.denominator == 1 and ell > 0 and ell % 2 == 1
    physical = streaming_count(n)
    assert physical['period'] == ell+1 and physical['epsilon'] == int(sigma == -1)
    next_fibres = Counter(project(y, n-2) for y in inputs) if n > 2 else Counter()
    return {'width': n, 'full_Catalan_states_enumerated': enumerated,
            'sector_states': sum(map(len, groups.values())), 'contracted_states': len(inputs),
            'literal_conjugacy_sweeps': physical_sweeps,
            'literal_conjugacy_gates': physical_sweeps*(n-1),
            'cycle_length_and_sign': cycles,
            'determinant_order_f': order_f, 'determinant_order_g': order_g,
            'determinant_leading_f': lead_f, 'determinant_leading_g': lead_g,
            'recovered_period': int(ell)+1, 'recovered_epsilon': int(sigma == -1),
            'next_deletion_fibre_histogram': dict(Counter(next_fibres.values())),
            'independent_physical_counter': physical}


def main():
    directory = Path(__file__).resolve().parent
    probes = [lower_cycle_probe(n) for n in (21, 24, 30, 31, 35)]
    controls = []
    for n in (*range(2, 31, 2), 32, 40, 48, 50):
        result, reference = count(n), streaming_count(n)
        assert result['status'] == 'exact'
        assert all(result[k] == reference[k] for k in ('period', 'epsilon', 'pulses'))
        controls.append({'contraction': result, 'independent_counter': reference})
    result = {'lower_cycle_probes': probes, 'complete_domains': [domain_table(n) for n in range(2, 13, 2)],
              'canonical_controls': controls,
              'limits': ['No compact determinant evaluation is supplied.',
                         'The direct contracted counter executes p_n-1 steps.',
                         'Cycle-atlas probes pay for the upper orbit as discovery input.',
                         'No uniform recursive closure or subexponential algorithm is established.']}
    sources = ('even_peak_contraction.py', 'eco_splice_probe.py', 'test_even_peak_contraction.py',
               'local_score_obstruction.py', 'mass_prefix.py', 'snaperz.py', 'sixteen_section.py',
               'scalar_counter.py')
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in sources}
    target = directory/'results/even-peak-contraction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(target), 'canonical_controls': len(controls),
                      'domain_states': sum(r['contracted_states'] for r in result['complete_domains']),
                      'lower_cycle_probes': [(r['width'], r['status'], r['lower_states_constructed'])
                                             for r in probes]}, indent=2))


if __name__ == '__main__':
    main()
