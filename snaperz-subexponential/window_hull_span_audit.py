"""Measure canonical static spans, charging complete reference laps."""

import argparse
import hashlib
import json
from pathlib import Path

from canonical_membership import normalize_to_section
from eroding_prefix import ErasureClassifier, ErasureLimit
from snaperz import sweep
from window_hull_span import HullLimit, minimum_span


def streaming_erasure(state, sweep_cap=5000000):
    """Literal erasure with Brent cycle detection and O(n) cells of space."""
    if type(sweep_cap) is not int or sweep_cap < 1:
        raise ValueError('positive sweep cap required')
    current = anchor = tuple(state)
    power, length, gates = 1, 0, 0
    if not current:
        return {'core': 0, 'time_to_empty': 0, 'literal_sweeps': 0, 'literal_gates': 0}
    for elapsed in range(1, sweep_cap+1):
        gates += len(current)-1
        current = sweep(current)
        if current[-1] == 1:
            current = current[:-1]
        work = {'literal_sweeps': elapsed, 'literal_gates': gates}
        if not current:
            return {'core': 0, 'time_to_empty': elapsed, **work}
        length += 1
        if current == anchor:
            return {'core': len(current), 'time_to_empty': None, **work}
        if length == power:
            anchor = current
            power *= 2
            length = 0
    return {'status': 'cap', 'sweep_cap': sweep_cap, **work}


def audit(widths, orbit_cap=1500000, hull_cap=300000000):
    profiles = []
    for n in widths:
        if not 1 <= n < 256:
            raise ValueError('this audit uses byte-packed states below width 256')
        state = root = bytes((n,)+(0,)*(n-1))
        orbit = []
        while not orbit or state != root:
            if len(orbit) >= orbit_cap:
                break
            orbit.append(state)
            state = bytes(sweep(state))
        reference = {'reference_sweeps': len(orbit),
                     'reference_gates': len(orbit)*(n-1),
                     'reference_orbit_complete': state == root}
        if state != root:
            row = {'width': n, 'status': 'orbit_cap', **reference}
        else:
            try:
                row = minimum_span(orbit, hull_cap)
            except HullLimit as error:
                row = {'width': n, 'status': 'hull_cap', 'capped_work': error.work}
            else:
                row['status'] = 'complete'
                row['orbit_sha256'] = hashlib.sha256(b''.join(orbit)).hexdigest()
                row['reference_terminal_states'] = sum(x[-1] for x in orbit)
                span = row['minimum_span']
                assert row['profiles'][span]['terminal_states'] == row['reference_terminal_states']
                if row['witness'] is not None:
                    witness = bytes(row['witness'])
                    assert witness not in set(orbit)
                    matches, comparisons = [], 0
                    for i in range(n-span+2):
                        for t, x in enumerate(orbit):
                            comparisons += 1
                            if witness[i:i+span-1] == x[i:i+span-1]:
                                matches.append(t)
                                break
                        else:
                            raise AssertionError('false positive has an unmatched window')
                    row['witness_window_phases'] = matches
                    row['witness_phase_comparisons'] = comparisons
                    classifier = ErasureClassifier(100000)
                    try:
                        core, depth = classifier.classify(witness)
                        row['witness_erasure'] = {'core': core, 'time_to_empty': depth}
                    except ErasureLimit:
                        row['witness_erasure'] = {'status': 'cap', 'state_cap': 100000}
                    row['witness_erasure']['work'] = classifier.statistics()
                    if row['witness_erasure'].get('status') == 'cap':
                        row['witness_erasure']['followup'] = streaming_erasure(witness)
                    if n > 16:
                        row['witness_suspension'] = normalize_to_section(witness)
                        erasure = row['witness_erasure'].get('followup', row['witness_erasure'])
                        row['minimum_certified_on_erodible_suspension'] = (
                            erasure.get('core') == 0 and
                            row['witness_suspension']['status'] == 'in_suspension')
            row.update(reference)
        profiles.append(row)
        print(json.dumps({k: row[k] for k in ('width', 'status', 'minimum_span',
                          'positive_states', 'minimum_certified_on_erodible_suspension')
                          if k in row}), flush=True)
    directory = Path(__file__).resolve().parent
    sources = ('window_hull_span.py', 'window_hull_span_audit.py', 'snaperz.py',
               'canonical_membership.py', 'eroding_prefix.py')
    return {'profiles': profiles, 'orbit_cap': orbit_cap, 'hull_work_cap_per_call': hull_cap,
            'scope': ['exact finite canonical-span diagnostics; no asymptotic lower bound',
                      'complete reference laps supply the positive sets',
                      'a reported span is minimal for arbitrary position-dependent window constraints',
                      'promise equality is claimed only for certified erodible suspension witnesses',
                      'caps do not certify a minimum span'],
            'source_sha256': {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                             for name in sources}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--widths', type=int, nargs='+', default=list(range(1, 41))+[50, 69])
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    result = audit(args.widths)
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
