"""Independent scalar replay of local-density and compact-cycle certificates."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import hashlib
import json

from local_density import (bounded_words, compact_cycles, extra_unit_witness,
                           modular_rank_certificate, nearest_certificate,
                           nearest_probes)
from scalar_counter import _advance


def scalar_step(state, *, expand=False):
    result = list(state)+([0] if expand else [])
    _advance(result)
    return tuple(result)


def windows(state, support):
    """Independent profile, including a different padding implementation."""
    result = Counter()
    for start in range(1-support, len(state)):
        word = tuple(state[j] if 0 <= j < len(state) else 0
                     for j in range(start, start+support))
        if any(word):
            result[word] += 1
    return result


def catalan(state):
    surplus = 0
    for value in state:
        surplus += value-1
        if surplus < 0:
            return False
    return surplus == 0


def charge(state, density):
    return sum(count*density(*word) for word, count in windows(state, 2).items())


def nearest_audit():
    cap, gates, count = 64, 0, 0
    for _, before, after in nearest_probes(cap):
        assert catalan(before) and catalan(after)
        assert scalar_step(before) == after
        count += 1
        gates += len(before)-1
    assert count == cap*(cap-1)+2
    checks = []
    for selector in range(4):
        def density(a, b):
            if a+b == 0:
                return 0
            perturbation = ((a*b+2*a+b) % 7 if selector == 0 else
                            int((a, b) == (2, 1)) if selector == 1 else
                            ((a+1)*(b+3)) % 11 if selector == 2 else 0)
            return 3*a+(b**5-3*b**2)-(a**5-3*a**2)+Fraction(perturbation, 19)

        small_cap = 9
        result = nearest_certificate(small_cap, density)
        epsilon = max(abs(charge(scalar_step(before), density)-charge(before, density))
                      for _, before, _ in nearest_probes(small_cap))
        assert result['maximum_probe_defect'] == epsilon
        coefficient = density(1, 1)
        maximum = Fraction(0)
        word_count = 0
        for state in bounded_words(5, small_cap):
            mass = sum(state)
            difference = abs(charge(state, density)-coefficient*mass)
            assert difference <= 7*mass*epsilon
            if mass and epsilon:
                maximum = max(maximum, difference/(mass*epsilon))
            word_count += 1
        for a in range(small_cap+1):
            for b in range(small_cap-a+1):
                residual = abs(density(a, b)-a*coefficient-density(0, b)+density(0, a))
                bound = 0 if a == 0 else a+4 if b == 0 else a+1 if b == 1 else a+2*b+3
                assert residual <= bound*epsilon
        checks.append({'density_selector': selector, 'mass_cap': small_cap,
                       'words': word_count, 'epsilon': str(epsilon),
                       'maximum_charge_error_over_mass_epsilon': str(maximum)})
    return {'probe_mass_cap': cap, 'verified_catalan_transitions': count,
            'scalar_verification_gates': gates, 'stability_checks': checks}


def locality_audit():
    checks, gates = 0, 0
    for support in range(1, 7):
        for width in range(7):
            head = support+width+2
            root = (head,)+(0,)*(head-1)
            root_after = scalar_step(root)
            for state in bounded_words(width, 6):
                mass = sum(state)
                embedded = (head,)+(0,)*(support+1)+state+(0,)*mass
                assert catalan(embedded)
                embedded_after = scalar_step(embedded)
                state_after = scalar_step(state, expand=True)
                difference = Counter()
                for sign, word in ((1, embedded_after), (-1, embedded),
                                   (-1, root_after), (1, root),
                                   (-1, state_after), (1, state)):
                    for pattern, count in windows(word, support).items():
                        difference[pattern] += sign*count
                assert all(value == 0 for value in difference.values())
                checks += 1
                gates += len(embedded)-1+width
            gates += len(root)-1
    return {'supports': [1, 6], 'word_widths': [0, 6], 'word_mass_cap': 6,
            'formal_profile_identity_checks': checks, 'scalar_gates': gates}


def rank_audit(support, cap):
    result = modular_rank_certificate(support, cap)
    keys = list(bounded_words(support, cap))
    keys.remove((0,)*support)
    # Production uses lexicographic coordinates and highest pivots. Change
    # both the coordinate order and pivot direction for independent replay.
    keys.sort(key=lambda word: (sum(word), word[::-1]))
    index = {word: i for i, word in enumerate(keys)}
    basis, digest, replay_gates = {}, hashlib.sha256(), 0
    for state in result['independent_inputs']:
        after = scalar_step(state, expand=True)
        row = 0
        for word in (state, after):
            for pattern, count in windows(word, support).items():
                if count % 2:
                    row ^= 1 << index[pattern]
        while row:
            pivot = row & -row
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
        assert row, 'a supposedly independent witness was dependent on replay'
        digest.update(bytes(state))
        replay_gates += len(state)
    assert len(basis) == result['rank']
    cycles = compact_cycles(support, cap)
    # The listed cases are completely explained by top-mass compact cycles.
    # This equality is deliberately NOT asserted for arbitrary parameters.
    assert result['target_rank']-result['rank'] == len(cycles)
    cycle_rows = []
    for cycle in cycles:
        for phase, following in zip(cycle, cycle[1:]+cycle[:1]):
            assert scalar_step(phase, expand=True) == following+(0,)
            replay_gates += support
            assert sum(count for pattern, count in windows(phase, support).items()
                       if pattern in cycle) == 1
        witness = extra_unit_witness(cycle)
        assert witness and catalan(witness['before']) and catalan(witness['after'])
        assert scalar_step(witness['before']) == witness['after']
        charges = [sum(count for pattern, count in windows(word, support).items()
                       if pattern in cycle) for word in (witness['before'], witness['after'])]
        assert charges == [1, 0]
        replay_gates += len(witness['before'])-1
        cycle_rows.append({'phases': cycle, 'one_extra_unit_witness': witness})
    result.pop('independent_inputs')
    result.update({'replayed_rank': len(basis), 'input_bytes_sha256': digest.hexdigest(),
                   'independent_scalar_gates': replay_gates,
                   'compact_cycle_charges': cycle_rows,
                   'classification_fields': ['F_2', 'Q', 'R']})
    return result


def main():
    results = []
    for support, cap in ((2, 12), (3, 4), (3, 5), (4, 6), (4, 7),
                         (5, 10), (6, 12), (6, 13)):
        row = rank_audit(support, cap)
        results.append(row)
        print(support, cap, row['rank'], row['target_rank'], flush=True)
    result = {'scope': 'Uniform additive local densities; no canonical period bound',
              'nearest_neighbors': nearest_audit(), 'locality_bridge': locality_audit(),
              'finite_mass_classifications': results,
              'witness_reproduction': 'modular_rank_certificate returns every selected input; '
              'this audit reconstructs its row using the scalar oracle and a different '
              'feature order and pivot direction. Input digests concatenate fixed-width '
              'byte tuples in generator order.'}
    sources = ('local_density.py', 'local_density_audit.py', 'test_local_density.py',
               'snaperz.py', 'scalar_counter.py', 'sixteen_section.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in sources}
    Path('results/local-density-conservation.json').write_text(json.dumps(result, indent=2)+'\n')


if __name__ == '__main__':
    main()
