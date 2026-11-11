"""Paid contact construction, offline clocks, and independent erasure checks."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from completion_from_code import deletion_code
from contact_lattice import contact_row
from contact_observer import (PeriodicContactCode, clock_profile, decode_events,
                              local_contact_rules, phantom_four,
                              realize_erodible_history)
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance
from snaperz import states


def add_work(total, work, prefix=''):
    for key, value in work.items():
        if key.startswith('peak_'):
            total[prefix + key] = max(total[prefix + key], value)
        else:
            total[prefix + key] += value


def scalar_erasure(source, work):
    current = list(source)
    for elapsed in range(2_000_001):
        if not current:
            return elapsed
        if elapsed == 2_000_000:
            break
        work['erasure_sweeps'] += 1
        work['erasure_gates'] += max(0, len(current) - 1)
        _advance(current)
        if current[-1]:
            assert current[-1] == 1
            current.pop()
    raise RuntimeError('independent erasure reference cap exhausted')


def complete_domains():
    classifier = ErasureClassifier()
    rows = []
    work = Counter()
    for width in range(1, 13):
        seen = set()
        counts = Counter()
        for source in states(width):
            if source in seen:
                continue
            orbit = []
            current = list(source)
            while not orbit or tuple(current) != source:
                orbit.append(tuple(current))
                seen.add(tuple(current))
                work['ordinary_sweeps'] += 1
                work['ordinary_gates'] += width - 1
                _advance(current)
            contacts = tuple(map(contact_row, orbit))
            work['contact_scan_coordinates'] += width * len(orbit)
            assert local_contact_rules(width, contacts)
            counts['cycles'] += 1
            profile = clock_profile(width, contacts)
            add_work(work, profile['work'], 'profile_')
            core, _ = classifier.classify(source)
            if core:
                assert profile['status'] == 'missing_contact'
                assert all(not (mask >> (profile['cut'] - 1)) & 1 for mask in contacts)
                counts['nonerodible_cycles'] += 1
                continue
            assert profile['status'] == 'complete'
            counts['erodible_cycles'] += 1
            counts['erodible_phases'] += len(orbit)
            for phase, state in enumerate(orbit):
                assert profile['clocks'][phase] == classifier.classify(state)[1]
            realized = realize_erodible_history(width, contacts)
            assert realized['status'] == 'realized'
            assert realized['state'] == source
            assert realized['period'] == len(orbit)
            assert realized['terminal_visits'] == sum(x[-1] for x in orbit)
            add_work(work, realized['table_work'], 'realizer_table_')
            add_work(work, realized['decoding']['work'], 'realizer_')
            add_work(work, realized['verification_work'], 'realizer_')
            if width <= 9:
                table = PeriodicContactCode(width, contacts)
                for phase, state in enumerate(orbit):
                    code = table.code(phase)
                    reference = deletion_code(state, 100000)
                    assert reference['status'] == 'complete'
                    assert tuple(code['events']) == reference['events']
                    decoded = decode_events(code['events'], 100000)
                    assert decoded['status'] == 'complete'
                    assert decoded['state'] == state
                    counts['codes_and_inverse_checks'] += 1
                    add_work(work, reference['work'], 'code_reference_')
                    add_work(work, decoded['work'], 'code_decoder_')
                add_work(work, table.work, 'code_table_')
        counts['states'] = len(seen)
        rows.append({'width': width, **dict(counts)})
        print('Complete observer domain', width, dict(counts), flush=True)
    return {'rows': rows, 'work': dict(work),
            'classifier_work': classifier.statistics()}


def large_profiles():
    rows = []
    for width in (35, 50, 69):
        work = Counter()
        source = (width,) + (0,) * (width - 1)
        current = list(source)
        contacts = []
        captured = {}
        visits = 0
        for phase in range(2_000_000):
            if phase and tuple(current) == source:
                break
            if phase in (0, 1, width - 1):
                captured[phase] = tuple(current)
            contacts.append(contact_row(current))
            visits += current[-1]
            work['contact_scan_coordinates'] += width
            work['ordinary_sweeps'] += 1
            work['ordinary_gates'] += width - 1
            _advance(current)
        else:
            raise RuntimeError('large profile construction exhausted its cap')
        period = len(contacts)
        captured[period - 1] = inverse_sweep(source)
        work['inverse_sample_sweeps'] += 1
        work['inverse_sample_gates'] += width - 1
        profile = clock_profile(width, contacts)
        assert profile['status'] == 'complete'
        h = profile['clocks'][0]
        s = period - width + 1
        excesses = []
        for phase, value in enumerate(profile['clocks']):
            assert value >= width
            assert 1 + profile['clocks'][(phase + 1) % period] - value >= 0
            assert (value <= period - phase if phase < s else
                    value == period - phase + h)
            if value > period:
                excesses.append(value - period)
        e = max(0, h - s)
        assert excesses == list(range(e, 0, -1))
        samples = []
        for phase, state in sorted(captured.items()):
            independent = scalar_erasure(state, work)
            assert independent == profile['clocks'][phase]
            samples.append({'phase': phase, 'state': state, 'clock': independent})
        contact_digest = sha256()
        clock_digest = sha256()
        for mask in contacts:
            contact_digest.update(mask.to_bytes((width + 7) // 8, 'little'))
        for value in profile['clocks']:
            clock_digest.update(value.to_bytes(8, 'little'))
        rows.append({'width': width, 'period': period, 'terminal_visits': visits,
                     'minimum_clock': min(profile['clocks']),
                     'maximum_clock': max(profile['clocks']),
                     'root_clock': h, 'profile_work': profile['work'],
                     'reference_work': dict(work), 'samples': samples,
                     'contact_hash_little_endian_fixed_width': contact_digest.hexdigest(),
                     'clock_hash_little_endian_8_bytes': clock_digest.hexdigest()})
        print('Large contact profile', width, period, h, flush=True)
    return rows


def phantom_checks():
    rows = []
    for repeat in [*range(17), 100]:
        width, contacts = phantom_four(repeat)
        assert local_contact_rules(width, contacts)
        result = realize_erodible_history(width, contacts)
        assert result['status'] == 'no_erodible_realization'
        rows.append({'repetitions': repeat, 'width': width,
                     'result': result})
    return rows


def audit(output):
    here = Path(__file__).resolve().parent
    names = ('contact_observer.py', 'contact_observer_audit.py',
             'test_contact_observer.py', 'contact_lattice.py',
             'arithmetic_return_family.py', 'completion_from_code.py',
             'eroding_prefix.py', 'scalar_counter.py', 'snaperz.py')
    result = {'source_hashes': {
        name: sha256((here / name).read_bytes()).hexdigest() for name in names},
        'complete_domains': complete_domains(), 'status': 'complete_domains_only'}
    Path(output).write_text(json.dumps(result, indent=2) + '\n')
    result['large_profiles'] = large_profiles()
    result['phantoms'] = phantom_checks()
    result['status'] = 'complete'
    result['scope'] = [
        'The observer theorem does not assume the contact-lattice conjecture.',
        'Input contact histories are constructed and charged explicitly.',
        'Profile extraction uses no additional physical sweeps.',
        'Realizability and inverse decoding are separately charged.',
        'The phantom words satisfy only necessary binary conditions.',
        'No compressed history constructor or subexponential counter is established.']
    Path(output).write_text(json.dumps(result, indent=2) + '\n')


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    audit(args.output)
