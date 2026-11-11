"""Finite independent audits; every orbit traversal and power is charged."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import (Family, canonical_count, inverse_sweep,
                                     section_return)
from crossing_duality import retiming_word
from exploratory_leads import end_zero_lift, signed_family_step
from family_reversal import (family_reflection, half_lap_count,
                             normalize_section, section_lift)
from snaperz import states, sweep
from test_family_reversal import compositions, inject, literal_return


def positions(x):
    return tuple(i for i, count in enumerate(x) for _ in range(count))


def mass_shells():
    constructor, independent, checks = Counter(), Counter(), Counter()
    digest = sha256()
    for width in range(1, 7):
        for mass in range(10):
            for x in compositions(width, mass):
                dx = retiming_word(x, constructor)
                assert retiming_word(dx, constructor) == x
                assert retiming_word(inverse_sweep(x), constructor) == sweep(dx)
                assert retiming_word(inject(x), constructor) == (dx[0] + 1,) + dx[1:]
                independent['identity_gates'] += 3 * (width - 1)

                # Independent first passage construction, including t=0 hits.
                crossings, y = [None] * width, x
                for t in range(mass + 1):
                    prefix = 0
                    for i, a in enumerate(y):
                        prefix += a
                        if crossings[i] is None and t + 1 - prefix >= 1:
                            crossings[i] = t
                        independent['clock_coordinates'] += 1
                    if t < mass:
                        y = inverse_sweep(y)
                        independent['clock_gates'] += width - 1
                first_differences = (crossings[0],) + tuple(b - a for a, b in zip(crossings, crossings[1:]))
                assert first_differences == dx

                # Check the particle-local rule used in the creation proof.
                before, predicted = positions(x), []
                occupied = set(before)
                for m, p in enumerate(before):
                    if m and before[m - 1] == p - 1:
                        predicted.append(p - 1)
                    elif m and before[m - 1] == p and p < width - 1 and p + 1 not in occupied:
                        predicted.append(p + 1)
                    else:
                        predicted.append(p)
                assert tuple(predicted) == positions(inverse_sweep(x))
                independent['particle_rule_gates'] += width - 1
                checks['particle_rule_coordinates'] += mass
                checks['first_crossing_coordinates'] += width
                checks['sources'] += 1
                checks['noncritical_mass_sources'] += mass != width
                digest.update(repr((x, dx, crossings)).encode())
    return dict(checks=dict(checks), constructor_work=dict(constructor),
                independent_work=dict(independent), certificate_sha256=digest.hexdigest())


def family_permutations():
    rows, constructed, reflection = [], Counter(), Counter()
    parameters = ((0, 0), (0, 3), (2, -3), (-2, 3), (-3, -2),
                  (3, 1), (5, 0), (7, 5), (15, 15), (31, 435))
    digest = sha256()
    for n in range(1, 9):
        domain = tuple(states(n))
        for d, q in parameters:
            f, c = {}, {}
            for x in domain:
                f[x] = signed_family_step(x, d, q, constructed)
                c[x] = family_reflection(x, d, reflection)
            assert set(f.values()) == set(c.values()) == set(domain)
            inv = {y: x for x, y in f.items()}
            for x in domain:
                assert c[c[x]] == x and c[x][0] == x[0]
                assert c[f[c[x]]] == inv[x]
            rows.append(dict(width=n, d=d, q=q, states=len(domain),
                             reflection_fixed_states=sum(c[x] == x for x in domain)))
            digest.update(repr((list(f.items()), list(c.items()))).encode())
    return dict(rows=rows, constructed_family_work=dict(constructed),
                reflection_work=dict(reflection), certificate_sha256=digest.hexdigest(),
                scope='Complete small Catalan permutation tables, not a scalable counter.')


def section_clocks():
    direct, reflection, normalization, checks = Counter(), Counter(), Counter(), Counter()
    corrections, digest = Counter(), sha256()
    for n in range(1, 6):
        for x in states(n):
            for r in (1, 2, 3):
                source = section_lift(x, r)
                for family in (Family(3, 1), Family(7, 5), Family(31, 435)):
                    y, steps, elapsed = literal_return(family, source, r, work=direct)
                    cy = family_reflection(y, family.d, reflection)
                    z, reverse_steps, reverse_elapsed = literal_return(family, cy, r, work=direct)
                    assert z == family_reflection(source, family.d, reflection)
                    assert reverse_steps == steps
                    delta = y[0] - source[0]
                    assert reverse_elapsed == elapsed + delta
                    assert 2 * reverse_elapsed - delta == 2 * elapsed + delta
                    nx = normalize_section(source, r, normalization)
                    ny = normalize_section(y, r, normalization)
                    ncy = normalize_section(cy, r, normalization)
                    nz = normalize_section(z, r, normalization)
                    d2 = family.d + 2 * r
                    assert ncy == family_reflection(ny, d2, reflection)
                    assert nz == family_reflection(nx, d2, reflection)
                    assert elapsed - nx[0] - d2 == reverse_elapsed - ncy[0] - d2
                    checks['return_pairs'] += 1
                    checks['family_steps_each_direction'] += steps
                    checks['nonzero_clock_corrections'] += delta != 0
                    corrections[delta] += 1
                    digest.update(repr((source, y, steps, elapsed, z, reverse_elapsed)).encode())
    failures = [section_return(Family(31, 435), x, r)
                for r, x in ((1, (2, 0, 1)), (2, (1, 1, 1)), (3, (1, 1)))]
    assert all(not result['dynamic_exponent_identity'] for result in failures)
    return dict(checks=dict(checks), clock_correction_histogram=dict(sorted(corrections.items())),
                direct_return_work=dict(direct), reflection_work=dict(reflection),
                normalization_work=dict(normalization), endpoint_closure_counterexamples=failures,
                certificate_sha256=digest.hexdigest())


def padding():
    reflection, checks = Counter(), 0
    for n in range(1, 8):
        for x in states(n):
            for amount in (1, 3, 8):
                for d in (-3, 0, 7, 31):
                    assert family_reflection(end_zero_lift(x, amount), d, reflection) == end_zero_lift(
                        family_reflection(x, d, reflection), amount)
                    checks += 1
    return dict(identities=checks, reflection_work=dict(reflection),
                scope='Commutation only; does not turn positive q into negative q.')


def canonical_counts():
    rows = []
    for n, removed in ((3, 2), (4, 2), (8, 4), (16, 8), (17, 16),
                       (18, 16), (21, 16), (35, 16), (50, 16), (69, 16)):
        result = half_lap_count(n, removed)
        baseline = canonical_count(n, removed)
        assert result['status'] == baseline['status'] == 'complete'
        for key in ('period', 'epsilon', 'pulses', 'midpoint'):
            assert result[key] == baseline[key]
        assert result['family_period'] == baseline['period_statistics']['family_steps']
        assert result['executed_family_steps'] == (result['family_period'] + 1) // 2

        # Independent ordinary orbit with the section-parity readout.
        root = (n,) + (0,) * (n - 1)
        x, period, visits, midpoint = root, 0, 0, None
        while True:
            if period == result['period'] // 2 and result['period'] % 2 == 0:
                midpoint = x
            visits += x[-1]
            period += 1
            x = sweep(x)
            if x == root:
                break
            assert period < 2000000, 'explicit ordinary audit cap exhausted'
        assert period == result['period'] and visits % 2 == result['epsilon']
        assert midpoint == result['midpoint']
        rows.append(dict(result=result, ordinary_terminal_one_visits=visits,
                         ordinary_verification_gates=period * (n - 1),
                         baseline_period_work=baseline['period_statistics'],
                         baseline_complete_count_work=baseline['total_statistics']))
    return rows


def main():
    result = dict(mass_shells=mass_shells(), family_permutations=family_permutations(),
                  section_clocks=section_clocks(), padding=padding(), canonical=canonical_counts())
    directory = Path(__file__).parent
    sources = ('family_reversal.py', 'family_reversal_audit.py', 'test_family_reversal.py',
               'crossing_duality.py', 'arithmetic_return_family.py', 'exploratory_leads.py', 'snaperz.py')
    result['source_sha256'] = {name: sha256((directory / name).read_bytes()).hexdigest() for name in sources}
    path = directory / 'results/family-reversal.json'
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(path=str(path), mass_shells=result['mass_shells']['checks'],
                         section_clocks=result['section_clocks']['checks'],
                         permutation_states=sum(r['states'] for r in result['family_permutations']['rows']),
                         padding_checks=result['padding']['identities'], canonical_cases=len(result['canonical']))))


if __name__ == '__main__':
    main()
