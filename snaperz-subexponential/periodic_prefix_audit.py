"""Matched full-cost audit for dynamically certified silent prefixes."""

from hashlib import sha256
import json
from pathlib import Path

import erasure_profile_audit as harness
from color_floor_profiles import ColorFloorEngine
from periodic_prefix_profiles import PeriodicPrefixEngine, count_with_periodic_prefixes
from test_periodic_prefix_profiles import HARD_PREFIX_SOURCE


def audit():
    here = Path(__file__).resolve().parent
    scalar = harness.Reference()
    controls = []
    for cls in (ColorFloorEngine, PeriodicPrefixEngine):
        engine = cls(**harness.CAPS)
        result = engine.power(HARD_PREFIX_SOURCE, 435)
        assert (result.state, result.visits, result.events) == scalar.profile(HARD_PREFIX_SOURCE, 435)
        row = dict(engine=cls.__name__, source=HARD_PREFIX_SOURCE, horizon=435,
                   endpoint=result.state, visits=result.visits, events=result.events,
                   work=dict(engine.work))
        if isinstance(engine, PeriodicPrefixEngine):
            cycle, phase = engine.prefix_memo[HARD_PREFIX_SOURCE[:12]]
            row['prefix_certificate'] = dict(cycle=cycle, phase=phase,
                                               width=12, mass=16, period=len(cycle))
            current = list(cycle[0])
            for state in cycle:
                assert tuple(current) == state and current[-1] == 0
                scalar.advance(current)
            assert tuple(current) == cycle[0] and len(set(cycle)) == len(cycle)
        controls.append(row)
    old_engine, old_counter = harness.ProfileEngine, harness.count_with_profiles
    try:
        harness.ProfileEngine = PeriodicPrefixEngine
        harness.count_with_profiles = count_with_periodic_prefixes
        result = harness.audit()
    finally:
        harness.ProfileEngine, harness.count_with_profiles = old_engine, old_counter
    for label, path in (('baseline', 'results/erasure-profiles.json'),
                        ('previous_joint_floor', 'results/color-floor-profiles.json')):
        previous = json.loads((here / path).read_text())
        table = {(row['width'], row['cut_rule']): row for row in
                 previous['canonical_controls'] + previous['alternative_cut_controls']}
        for row in result['canonical_controls'] + result['alternative_cut_controls']:
            old = table[row['width'], row['cut_rule']]
            row[label] = {k: old[k] for k in ('status', 'work', 'diagnostic_seconds')}
        for row, old in zip(result['hard_code_controls'], previous['hard_code_controls']):
            assert row['source'] == tuple(old['source'])
            row[label] = {k: old[k] for k in ('status', 'work', 'diagnostic_seconds')}
        result['fixture_sha256'][path] = sha256((here / path).read_bytes()).hexdigest()
    result['result'] = 'Paid silent surplus-prefix compilation replaces actual long power construction'
    result['kernel_parameters'] = dict(maximum_prefix_width=12, maximum_prefix_period=64,
                                       minimum_power_horizon=128)
    result['representative_power_controls'] = controls
    result['additional_reference_work'] = dict(scalar.work)
    for name in ('color_floor_profiles.py', 'test_color_floor_profiles.py',
                 'color_one_barrier.py', 'cubic_boolean_invariants.py',
                 'local_score_obstruction.py', 'periodic_prefix_profiles.py',
                 'periodic_prefix_audit.py', 'test_periodic_prefix_profiles.py'):
        result['source_sha256'][name] = sha256((here / name).read_bytes()).hexdigest()
    result['limitations'] += [
        'Prefix construction includes successful, leaking and period-capped probes.',
        'A capped prefix probe rejects only this bounded kernel search, not permanent silence.',
        'Prefix memo entries, stored cycle references and live probe states share the record cap.',
        'No supplied cycle, endpoint or prefix catalogue is used by the cold counter.',
        'Finite performance gains do not bound the unsolved recursive queries or imply subexponential counting.']
    return result


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/periodic-prefix-profiles.json').write_text(
        json.dumps(result, indent=2) + '\n')
