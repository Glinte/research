"""Matched counter controls for the permanent surplus-one split."""

from hashlib import sha256
import json
from math import gcd, lcm
from pathlib import Path

import erasure_profile_audit as harness
from color_one_barrier import barrier_cut
from erasure_profiles import ProfileEngine
from local_score_obstruction import sector
from snaperz import states
from surplus_profiles import SurplusProfileEngine, count_with_surplus_profiles, surplus_cut


def audit():
    here = Path(__file__).resolve().parent
    old_engine, old_counter = harness.ProfileEngine, harness.count_with_profiles
    try:
        harness.ProfileEngine = SurplusProfileEngine
        harness.count_with_profiles = count_with_surplus_profiles
        result = harness.audit()
    finally:
        harness.ProfileEngine, harness.count_with_profiles = old_engine, old_counter
    baseline = json.loads((here / 'results/erasure-profiles.json').read_text())
    old = {(r['width'], r['cut_rule']): r for r in
           baseline['canonical_controls'] + baseline['alternative_cut_controls']}
    for row in result['canonical_controls'] + result['alternative_cut_controls']:
        previous = old[row['width'], row['cut_rule']]
        row['baseline'] = {k: previous[k] for k in ('status', 'work', 'diagnostic_seconds')}
    for row, previous in zip(result['hard_code_controls'], baseline['hard_code_controls']):
        assert row['source'] == tuple(previous['source'])
        row['baseline'] = {k: previous[k] for k in ('status', 'work', 'diagnostic_seconds')}

    scalar = harness.Reference()
    examples = []
    fixture = json.loads((here / 'results/query-costs.json').read_text())
    for job in fixture['hard_jobs']:
        record = job['representative_barrier_power']
        source, horizon = tuple(record['source']), record['horizon']
        plain, transformed = ProfileEngine(**harness.CAPS), SurplusProfileEngine(**harness.CAPS)
        a, b = plain.power(source, horizon), transformed.power(source, horizon)
        assert a == b and tuple(record['endpoint']) == b.state
        assert (b.state, b.visits, b.events) == scalar.profile(source, horizon)
        cut = surplus_cut(source)
        examples.append(dict(source=source, horizon=horizon, cut=cut,
                             factor_widths=None if cut is None else (cut + 1, len(source) - cut - 1),
                             endpoint=b.state, baseline=dict(plain.work),
                             transformed=dict(transformed.work)))

    # Two fixed, overfull silent buffers show that the split's ordinary
    # right factor can contain every even canonical problem. These are
    # certificates, not an inference that powering already finds periods.
    buffers = {4: (1,3,1,1,0), 14: (3,5,0,0,0,0,0)}
    certificates = []
    for period, root in buffers.items():
        current, orbit = list(root), []
        for phase in range(period):
            q = tuple(current)
            assert q not in orbit and q[-1] == 0
            assert barrier_cut(q + (0,)) == len(q) + 1
            assert sector(q + (0,)) == phase % 2
            assert surplus_cut(q + (0,)) is None
            orbit.append(q)
            scalar.advance(current)
        assert tuple(current) == root
        certificates.append(dict(period=period, root=root, orbit=orbit))
    embedding_checks = 0
    for n in range(2, 11, 2):
        for source in states(n):
            phase = sector(source)
            if phase is None:
                continue
            after = list(source)
            scalar.advance(after)
            for cert in certificates:
                q = cert['orbit'][1 - phase]
                embedded = q + source + (0,)
                assert sector(embedded) == 1 - phase
                assert barrier_cut(embedded) == len(embedded)
                assert surplus_cut(embedded) == len(q)
                actual = list(embedded)
                scalar.advance(actual)
                expected = cert['orbit'][(2 - phase) % cert['period']] + tuple(after) + (0,)
                assert tuple(actual) == expected
                embedding_checks += 1
    period_controls = []
    for n in range(2, 25, 2):
        source = (n,) + (0,) * (n - 1)
        period, visits = scalar.cycle(source)
        periods = []
        marked = None
        for cert in certificates:
            embedded = cert['root'] + source + (0,)
            current, observed = list(embedded), 0
            expected = lcm(cert['period'], period)
            # This is a charged verification using the known reference
            # bound, never the construction of an oracle period.
            for t in range(1, expected + 1):
                scalar.advance(current)
                observed += current[len(cert['root']) + n - 1]
                assert (tuple(current) == embedded) == (t == expected)
            periods.append(expected)
            if cert['period'] == 14:
                marked = observed % 2
        assert gcd(*periods) == period and marked == visits % 2
        period_controls.append(dict(width=n, period=period, buffer_periods=periods,
                                    inner_terminal_parity=marked))

    result['result'] = 'Permanent surplus-one cuts give smaller ordinary powers on actual hard queries'
    result['representative_power_controls'] = examples
    result['native_buffer_certificates'] = certificates
    result['native_embedding_checks'] = embedding_checks
    result['native_period_recovery_controls'] = period_controls
    result['additional_reference_work'] = dict(scalar.work)
    for name in ('surplus_profiles.py', 'test_surplus_profiles.py', 'surplus_profile_audit.py',
                 'color_one_barrier.py', 'local_score_obstruction.py'):
        result['source_sha256'][name] = sha256((here / name).read_bytes()).hexdigest()
    for name in ('results/erasure-profiles.json', 'results/query-costs.json'):
        result['fixture_sha256'][name] = sha256((here / name).read_bytes()).hexdigest()
    result['limitations'] += [
        'Some whole color-one blocks have no proper surplus-one split.',
        'Neither factor sizes nor the number of remaining queries have a subexponential bound.',
        'The native period reduction needs two primitive periods and a marked inner parity;',
        'fast endpoint powering alone is not asserted to supply those period oracles.']
    return result


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/surplus-profiles.json').write_text(
        json.dumps(result, indent=2) + '\n')
