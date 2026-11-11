"""Finite nonlinear-map controls and independently recounted canonical periods."""

from collections import Counter
import hashlib
import json
from math import isqrt, prod
from pathlib import Path

from scalar_counter import _advance
from unit_increment_periods import (box_states, lattice_certificate,
                                   necessary_dimension, prime_powers, small_unit_maps)


def reference_cycles(mapping, work):
    found = set()
    for root in mapping:
        path, seen, state = [], {}, root
        while state not in seen:
            seen[state] = len(path)
            path.append(state)
            state = mapping[state]
            work['reference_function_steps'] += 1
        orbit = tuple(path[seen[state]:])
        first = orbit.index(min(orbit))
        found.add(orbit[first:]+orbit[:first])
    return found


def small_box_audit(bounds):
    construction, verification, reference = {}, {}, Counter()
    period_counts, maps_with_transients = Counter(), 0
    for mapping in small_unit_maps(bounds, work=construction):
        certificate = lattice_certificate(bounds, mapping, verification)
        orbits = reference_cycles(mapping, reference)
        periods = {len(c) for c in orbits}
        assert periods == set(certificate['periods'])
        recurrent = sum(map(len, orbits))
        assert recurrent == certificate['recurrent_states']
        maps_with_transients += int(recurrent < len(mapping))
        period_counts.update(len(c) for c in orbits)
        # Separate all-pairs check of the two metric/order hypotheses.
        for x, fx in mapping.items():
            for y, fy in mapping.items():
                assert sum(abs(a-b) for a, b in zip(fx, fy)) <= sum(abs(a-b) for a, b in zip(x, y))
                if all(a <= b for a, b in zip(x, y)):
                    assert all(a <= b for a, b in zip(fx, fy))
                reference['metric_order_pairs'] += 1
    return dict(bounds=bounds, maps=construction['maps'], maps_with_transients=maps_with_transients,
                cycle_histogram=dict(sorted(period_counts.items())),
                enumeration_work=construction, certificate_work=verification,
                independent_work=dict(reference))


def canonical_audit(width, expected, sweep_cap=2000000):
    state, work = [width]+[0]*(width-1), Counter()
    terminal_visits = 0
    for time in range(1, sweep_cap+1):
        terminal_visits += state[-1]
        _advance(state)
        work['canonical_sweeps'] += 1
        work['canonical_gates'] += width-1
        if state[0] == width:
            assert state == [width]+[0]*(width-1)
            break
    else:
        raise RuntimeError('canonical validation cap exhausted')
    assert time == expected
    factors = prime_powers(time, work)
    assert prod(power for _, _, power in factors) == time
    for prime, exponent, power in factors:
        assert prime**exponent == power
        for divisor in range(2, isqrt(prime)+1):
            assert prime % divisor != 0
            work['primality_divisions'] += 1
    bound = max((power for _, _, power in factors), default=1)
    assert necessary_dimension(time) == bound
    return dict(width=width, primitive_period=time, terminal_visits=terminal_visits,
                factors=[dict(prime=p, exponent=e, prime_power=q) for p, e, q in factors],
                necessary_recurrent_dimension=bound, work=dict(work),
                scope='Finite necessary dimension; no asymptotic claim about canonical prime factors')


def nonlinear_boundary_controls():
    # Monotone but not l1-nonexpansive: a five-cycle inside a four-bit antichain.
    states = box_states((1,)*4)
    middle = [x for x in states if sum(x) == 2]
    ring = middle[:5]
    mapping = {x: ((0,)*4 if sum(x) < 2 else (1,)*4 if sum(x) > 2 else x) for x in states}
    mapping.update({x: ring[(i+1) % 5] for i, x in enumerate(ring)})
    for x in states:
        for y in states:
            if all(a <= b for a, b in zip(x, y)):
                assert all(a <= b for a, b in zip(mapping[x], mapping[y]))
    work = Counter()
    assert 5 in {len(c) for c in reference_cycles(mapping, work)}
    return dict(monotone_only_five_cycle=ring,
                nonmonotone_isometry=dict(bounds=[2], map=[2, 1, 0], period=2),
                finite_horizon_clock=dict(dimension=1, bound=20,
                                         update='min(x+1,20)', eventual_period=1),
                reference_work=dict(work))


def main():
    small = [small_box_audit(bounds) for bounds in ((3,), (1, 1), (2, 2), (1, 1, 1))]
    expected = {3: 5, 5: 13, 16: 466, 21: 1874, 35: 201661,
                39: 705972, 50: 439822, 69: 1125011}
    canonical = [canonical_audit(n, p) for n, p in expected.items()]
    here = Path(__file__).parent
    sources = ('unit_increment_periods.py', 'unit_increment_audit.py',
               'test_unit_increment_periods.py', 'unit-increment-period-obstruction.md',
               'scalar_counter.py')
    result = dict(scope='Nonlinear recurrent unit-increment representation obstruction; one-shot fixed-point reductions remain open',
                  exhaustive_boxes=small, canonical_controls=canonical,
                  hypothesis_controls=nonlinear_boundary_controls(),
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources},
                  references=['https://arxiv.org/html/2610.28241v1',
                              'https://sites.math.rutgers.edu/~nussbaum/Pubs/scheutznusslunel1998.pdf',
                              'https://pure.tue.nl/ws/portalfiles/portal/3160878/560857.pdf'])
    (here/'results'/'unit-increment-period-obstruction.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(exhaustive_maps=sum(r['maps'] for r in small),
                         canonical_controls=[{k:r[k] for k in ('width', 'primitive_period', 'necessary_recurrent_dimension')} for r in canonical],
                         canonical_sweeps=sum(r['work']['canonical_sweeps'] for r in canonical)), indent=2))


if __name__ == '__main__':
    main()
