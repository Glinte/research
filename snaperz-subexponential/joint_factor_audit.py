"""Reproducible controls for lossless shared A/EP factors and phase readouts."""

from collections import Counter
import hashlib
import json
from pathlib import Path
import time

from arithmetic_return_family import work_ledger
from eroding_prefix import ErasureClassifier
from joint_factor_obstruction import (membership_factor_bound, observable_factor,
                                      sparse_cyclic_period)
from recursive_invariant_obstruction import leading_one_return
from scalar_counter import _advance
from snaperz import states, sweep


def orbit_indices(permutation, seed):
    orbit, at = [seed], permutation[seed]
    while at != seed:
        orbit.append(at)
        at = permutation[at]
    return orbit


def canonical_phase_profile(child_width, cap=2000000):
    """Construct the readout by full laps, with a separate cap for each lap."""
    m, parent = child_width, child_width+1
    state = [parent]+[0]*m
    section = set()
    for phase in range(cap):
        if state[0] == 1:
            section.add(tuple(state[1:]))
        _advance(state)
        if state[0] == parent:
            parent_period = phase+1
            break
    else:
        return {'child_width': m, 'status': 'parent_lap_cap',
                'parent_sweeps': cap, 'parent_gates': cap*m,
                'stored_section_states': len(section)}
    result = {'child_width': m, 'parent_width': parent, 'parent_period': parent_period,
              'leading_one_visits': len(section), 'parent_sweeps': parent_period,
              'parent_gates': parent_period*m,
              'membership_bound': membership_factor_bound(m, len(section))}
    state, marks = [m]+[0]*(m-1), []
    for phase in range(cap):
        if tuple(state) in section:
            marks.append(phase)
        _advance(state)
        if state[0] == m:
            child_period = phase+1
            break
    else:
        return {**result, 'status': 'child_lap_cap', 'child_sweeps': cap,
                'child_gates': cap*(m-1), 'incomplete_marked_positions': marks}
    return {**result, 'status': 'complete', 'child_period': child_period,
            'child_sweeps': child_period, 'child_gates': child_period*(m-1),
            'child_membership_lookups': child_period, 'marked_positions': marks,
            'minimum_cyclic_phase_states': sparse_cyclic_period(child_period, marks),
            'section_constructor_is_full_parent_lap': True}


def audit():
    started, work, rows = time.monotonic(), Counter(), []
    for n in range(1, 12):
        domain = list(states(n))
        index = {x: i for i, x in enumerate(domain)}
        a = [index[sweep(x)] for x in domain]
        return_work = work_ledger()
        f = [index[leading_one_return(x, return_work)[0]] for x in domain]
        root = index[(n,)+(0,)*(n-1)]
        f_orbit = set(orbit_indices(f, root))
        a_orbit = orbit_indices(a, root)
        observations = {'root_marker': [int(i == root) for i in range(len(domain))],
                        'return_clock': [x[0]+1 for x in domain],
                        'canonical_F_membership': [int(i in f_orbit) for i in range(len(domain))]}
        factors = {}
        for name, observation in observations.items():
            _, factors[name] = observable_factor([a, f], observation)
            if name != 'canonical_F_membership':
                assert factors[name]['factor_states'] == len(domain)
            work['refinement_rows'] += factors[name]['refinement_rows']
            work['successor_label_reads'] += factors[name]['successor_label_reads']
        single = {}
        for name, permutation, count in [('A', a, len(a_orbit)), ('F', f, len(f_orbit))]:
            _, single[name] = observable_factor([permutation], observations['root_marker'])
            assert single[name]['factor_states'] == count+int(count < len(domain))
            work['refinement_rows'] += single[name]['refinement_rows']
            work['successor_label_reads'] += single[name]['successor_label_reads']
        work['domain_states_generated'] += len(domain)
        rows.append({'width': n, 'states': len(domain), 'A_root_period': len(a_orbit),
                     'F_root_period': len(f_orbit), 'shared_factors': factors,
                     'single_generator_controls': single,
                     'membership_bound': membership_factor_bound(n, len(f_orbit)),
                     'table_construction': {'ordinary_sweeps': len(domain),
                                            'ordinary_gates': len(domain)*(n-1),
                                            'return_work': return_work}})
    print('Finite shared-factor controls verified.', flush=True)

    # The parameter-3 shortcut is false: A^3 and F already fail to be
    # transitive at width four. Keep the complete root component as a
    # control against extrapolating the A/F theorem to arbitrary powers.
    domain = list(states(4))
    root = (4, 0, 0, 0)
    reached, pending = {root}, [root]
    while pending:
        x = pending.pop()
        for y in (sweep(sweep(sweep(x))), leading_one_return(x)[0]):
            if y not in reached:
                reached.add(y)
                pending.append(y)
    assert len(reached) == 7
    power_control = {'width': 4, 'power': 3, 'root_component': sorted(reached),
                     'domain_states': len(domain), 'transitive': False,
                     'ordinary_sweeps': 3*len(reached), 'return_evaluations': len(reached)}

    classifier = ErasureClassifier()
    erodible, following = (1, 3, 0, 0), leading_one_return((1, 3, 0, 0))[0]
    assert following == (3, 0, 1, 0)
    assert classifier.classify(erodible) == (0, 7)
    assert classifier.classify(following) == (4, None)
    domain_control = {'erodible_input': erodible, 'input_erasure_time': 7,
                      'F_output': following, 'output_core': 4,
                      'classification_work': classifier.statistics()}

    profiles = []
    for m in list(range(3, 40))+[49]:
        profile = canonical_phase_profile(m)
        profiles.append(profile)
        if profile['status'] != 'complete':
            print('Capped phase profile:', m, profile['status'], flush=True)
    print('Bounded canonical phase profiles completed.', flush=True)
    selected = next(row for row in profiles if row['child_width'] == 49)
    assert selected['parent_period'] == 439822 and selected['leading_one_visits'] == 104832
    assert selected['membership_bound']['fibre_size_divides'] == 468
    assert selected['membership_bound']['minimum_factor_states'] == 1088786848674395594133779

    base = Path(__file__).parent
    sources = ['joint_factor_obstruction.py', 'joint_factor_audit.py',
               'recursive_invariant_obstruction.py', 'arithmetic_return_family.py',
               'snaperz.py', 'scalar_counter.py', 'eroding_prefix.py']
    return {'status': 'verified', 'finite_shared_factors': rows,
            'finite_refinement_work': dict(work), 'powered_generator_countercontrol': power_control,
            'erodible_domain_countercontrol': domain_control, 'canonical_phase_profiles': profiles,
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                              for name in sources},
            'elapsed_seconds': time.monotonic()-started,
            'limitations': ['The exponential theorem concerns explicit common autonomous factors with an exact root marker or step clock.',
                            'Lossless arithmetic encodings, scheduled restricted uses, and return-only factors are not excluded.',
                            'Canonical-readout-only divisibility bounds use the supplied or enumerated leading-one count.',
                            'The sparse canonical phase patterns are finite observations, not all-width identities.',
                            'Phase period is a state-cardinality bound, not an arithmetic-description-size bound.']}


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).with_name('results')/'joint-factor-obstruction.json'
    path.write_text(json.dumps(result, indent=2)+'\n')
    complete = [x for x in result['canonical_phase_profiles'] if x['status'] == 'complete']
    print(json.dumps({'output': str(path), 'small_table_work': result['finite_refinement_work'],
                      'completed_phase_profiles': len(complete),
                      'complete_phase_profile_sweeps': sum(x['parent_sweeps']+x['child_sweeps'] for x in complete),
                      'all_phase_profile_sweeps_including_caps':
                          sum(x.get('parent_sweeps', 0)+x.get('child_sweeps', 0)
                              for x in result['canonical_phase_profiles']),
                      'seconds': result['elapsed_seconds']}, indent=2))
