"""Charge finite controls for the all-width boundary-information theorem."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from boundary_window_forcing import (autonomous_congruence, boundary_forcing_pair,
                                     membership_obstruction)
from canonical_membership import build_membership_index, suspension_size
from eroding_prefix import ErasureClassifier, erase_step
from scalar_counter import _advance
from sixteen_section import is_catalan
from snaperz import catalan_number, states, sweep


def audit():
    started, work, rows = time.monotonic(), Counter(), []
    for n in range(5, 10):
        domain = list(states(n))
        work['forcing_domain_states_generated'] += len(domain)
        for k in range(1, n-3):
            for hidden in range(3, n-k):
                r = n-k-hidden
                keys = {(x[:k], x[-r:]) for x in domain
                        if sum(x[:k])-k <= hidden-2 and sum(x[-r:]) < r}
                work['forcing_projection_rows_read'] += len(domain)
                carriers = Counter()
                for prefix, tail in keys:
                    for ignored in (0, 2):
                        pair = boundary_forcing_pair(prefix, tail, hidden+ignored, hidden)
                        a, b = pair['first'], pair['second']
                        assert is_catalan(a) and is_catalan(b)
                        aa, bb = sweep(a), sweep(b)
                        expected = sweep(pair['raised_tail'])
                        assert aa[:k] == bb[:k] and aa[-r:] == bb[-r:] == expected
                        assert 0 <= sum(aa[:k])-k <= hidden-2
                        work['forcing_pair_constructions'] += 1
                        work['forcing_constructor_gates'] += pair['construction_gates']
                        work['forcing_control_sweeps'] += 3
                        work['forcing_control_gates'] += 2*(len(a)-1)+max(0, r-1)
                        carriers[pair['carrier']] += 1
                rows.append({'width': n, 'prefix_width': k, 'hidden': hidden,
                             'suffix_width': r, 'base_pairs': len(keys),
                             'additional_hidden_cells_checked': [0, 2],
                             'carrier_cases': dict(carriers)})
    print('Forcing pairs and surplus closure verified.', flush=True)

    quotients = []
    for n in range(5, 12):
        domain = list(states(n))
        index = {x: i for i, x in enumerate(domain)}
        successor = [index[sweep(x)] for x in domain]
        work['quotient_domain_states_generated'] += len(domain)
        work['quotient_table_sweeps'] += len(domain)
        work['quotient_table_gates'] += len(domain)*(n-1)
        for hidden in (3, 4):
            for k in range(1, n-hidden):
                r = n-k-hidden
                labels, closure_work = autonomous_congruence(domain, successor, k, r)
                by_prefix = {}
                for i, state in enumerate(domain):
                    prefix = state[:k]
                    if sum(prefix)-k <= hidden-2:
                        if prefix in by_prefix:
                            assert by_prefix[prefix] == labels[i]
                        by_prefix[prefix] = labels[i]
                quotients.append({'width': n, 'prefix_width': k, 'hidden': hidden,
                                  'suffix_width': r, 'low_surplus_prefixes': len(by_prefix),
                                  'work': closure_work})
    print('Complete finite autonomous-factor quotients verified.', flush=True)

    certificates = []
    for k in range(1, 12):
        certificate = membership_obstruction(k)
        assert certificate['forced_states_at_threshold'] > certificate['relaxed_upper_at_threshold']
        controls = []
        for n in (certificate['all_widths_from'], 100, 1000):
            lower, upper = catalan_number(n-k), suspension_size(n, certificate['removed'])
            assert lower > upper
            controls.append({'width': n, 'forced_boundary_domain': lower,
                             'canonical_suspension_upper': upper})
        certificates.append({**certificate, 'integer_controls': controls})

    # The all-width forcing proof uses the full domain. Record an explicit
    # pair showing why its induction cannot simply be restricted to E.
    pair = boundary_forcing_pair((2,), (0, 0), 3)
    classifier = ErasureClassifier()
    first_core = classifier.classify(pair['first'])[0]
    second_core = classifier.classify(pair['second'])[0]
    assert (first_core, second_core) == (0, 6)
    domain_control = {'first': pair['first'], 'second': pair['second'],
                      'first_core': first_core, 'second_core': second_core,
                      'classification_work': classifier.statistics()}

    # A short prefix certificate puts every Catalan extension of 1^32
    # in I_16, independently of the width or continuation.
    known, elapsed, gates, drops = (1,)*32, 0, 0, []
    while not (len(known) >= 17 and known[0] >= 17 and not any(known[1:17])):
        assert elapsed < 1000 and len(known) >= 17
        after = erase_step(known)
        gates += len(known)-1
        elapsed += 1
        if len(after) != len(known):
            drops.append(elapsed)
        known = after
    uniform_prefix = {'initial': [1]*32, 'elapsed_sweeps': elapsed,
                      'known_prefix': known, 'deletion_times': drops, 'gate_evaluations': gates,
                      'scope': 'same prefix of A^elapsed(1^32 || z) for every Catalan z'}

    positive = (1,)*50
    negative = (1,)*32+(3, 0, 0)+(1,)*15
    assert positive[:32] == negative[:32] and positive[-15:] == negative[-15:]
    assert is_catalan(positive) and is_catalan(negative)
    # Both are root concatenations and hence erodible by root-append closure.
    root_blocks = [1]*32+[3]+[1]*15
    assert sum(((k,)+(0,)*(k-1) for k in root_blocks), ()) == negative
    index50 = build_membership_index(50)
    accepted, rejected = index50.query(positive), index50.query(negative)
    assert accepted['status'] == 'canonical' and rejected['status'] == 'noncanonical'
    assert accepted['normalization']['status'] == rejected['normalization']['status'] == 'in_suspension'
    # Independent full physical replay, retaining no complete orbit table.
    current, terminal, positive_phase, negative_phase = [50]+[0]*49, 0, None, None
    for phase in range(2000000):
        if tuple(current) == positive:
            positive_phase = phase
        if tuple(current) == negative:
            negative_phase = phase
        terminal += current[-1]
        _advance(current)
        if current[0] == 50:
            period = phase+1
            break
    else:
        raise RuntimeError('physical root replay cap reached')
    assert period == index50.period == 439822
    assert positive_phase == 49 and negative_phase is None and terminal == 71672
    collision = {'width': 50, 'prefix_width': 32, 'hidden': 3, 'suffix_width': 15,
                 'canonical_state': positive, 'noncanonical_state': negative,
                 'canonical_phase': positive_phase, 'negative_root_blocks': root_blocks,
                 'positive_query': accepted, 'negative_query': rejected,
                 'section_index_members': len(index50.members),
                 'section_index_construction_work': index50.construction_work,
                 'independent_physical_check': {'period': period, 'terminal_one_states': terminal,
                                                'negative_seen': False, 'sweeps': period,
                                                'gates': period*49}}
    base = Path(__file__).parent
    names = ['boundary_window_forcing.py', 'boundary_window_audit.py', 'snaperz.py',
             'scalar_counter.py', 'canonical_membership.py', 'arithmetic_return_family.py',
             'eroding_prefix.py', 'suffix_factor_obstruction.py']
    return {'status': 'verified', 'forcing_pairs': rows, 'finite_autonomous_quotients': quotients,
            'membership_obstructions': certificates, 'full_domain_qualification': domain_control,
            'uniform_suspension_prefix': uniform_prefix, 'filtered_collision': collision,
            'work': dict(work), 'elapsed_seconds': time.monotonic()-started,
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest() for name in names},
            'limitations': ['All-width suffix-forgetting theorem uses invariance on the full Catalan domain.',
                            'The erodible-suspension collision is a separately verified width-50 result.',
                            'Efficient symbolic counting of a larger invariant set is not exact root counting.',
                            'No lower bound on canonical period growth or all counting algorithms is claimed.']}


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).with_name('results')/'boundary-window-obstruction.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(path), 'work': result['work'],
                      'quotient_cases': len(result['finite_autonomous_quotients']),
                      'uniform_prefix': result['uniform_suspension_prefix'],
                      'seconds': result['elapsed_seconds']}, indent=2))
