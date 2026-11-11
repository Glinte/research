"""Independent coefficient and scalar audit of the all-range theorem."""

from collections import Counter
from pathlib import Path
import hashlib
import json

from local_density import bounded_words, compact_cycles
from local_range_reduction import conservation_witness, peel_steps
from scalar_counter import _advance


def profile(state, support):
    result = Counter()
    for start in range(1-support, len(state)):
        word = tuple(state[j] if 0 <= j < len(state) else 0
                     for j in range(start, start+support))
        if any(word):
            result[word] += 1
    return result


def combine(result, vector, sign=1):
    for word, count in vector.items():
        result[word] += sign*count


def q_coefficients(word):
    result = profile(word, len(word))
    combine(result, profile(word[1:], len(word)), -1)
    return result


def step(state):
    after = list(state)+[0]
    _advance(after)
    return tuple(after)


def audit_identity(prefix, u, v):
    support = len(prefix)+1
    target = q_coefficients(prefix+(u,))
    combine(target, q_coefficients(prefix+(v,)), -1)
    steps = list(peel_steps(prefix, u, v))
    proof, gates, maximum_mass = Counter(), 0, 0
    for row in steps:
        for sign, source in row['defect_terms']:
            combine(proof, profile(step(source), support), sign)
            combine(proof, profile(source, support), -sign)
            gates += len(source)
            maximum_mass = max(maximum_mass, sum(source))
        following = row['next_prefix']
        if following is not None:
            old_tail = row['prefix'][1:]
            new_tail = following[1:]
            old_leading = next((i for i, a in enumerate(old_tail) if a), len(old_tail))
            new_leading = next((i for i, a in enumerate(new_tail) if a), len(new_tail))
            assert new_leading > old_leading
            assert sum(new_tail)+1 == sum(old_tail)
    difference = Counter(target)
    combine(difference, proof, -1)
    assert not any(difference.values())
    assert len(steps) <= support-1
    assert maximum_mass <= sum(prefix)+max(u, v)+support-1
    digest_data = sorted((word, value) for word, value in target.items() if value)
    return {'steps': len(steps), 'scalar_gates': gates,
            'target_sha256': hashlib.sha256(json.dumps(digest_data).encode()).hexdigest()}


def formal_audit():
    totals, digest = Counter(), hashlib.sha256()
    for support in range(2, 10):
        for prefix in bounded_words(support-1, 5):
            for u, v in ((0, 1), (2, 0), (1, 4)):
                row = audit_identity(prefix, u, v)
                totals['identities'] += 1
                totals['transfer_steps'] += row['steps']
                totals['scalar_gates'] += row['scalar_gates']
                digest.update(bytes.fromhex(row['target_sha256']))
    # Build tails attaining all r-2 resets: A(z_k)=(z_(k-1),1).
    # The inverse is implemented directly here, independently of the
    # production transfer and reference forward sweep.
    tail, extremal = (), []
    for size in range(1, 33):
        before = list(tail+(1,))
        for i in range(size-2, -1, -1):
            a, b = before[i:i+2]
            if a and b == 0:
                before[i:i+2] = (1, a-1)
            elif a and b:
                before[i:i+2] = (a+1, b-1)
        tail = tuple(before)
        row = audit_identity((7,)+tail, 10**30+1, 10**40+3)
        assert row['steps'] == size+1
        extremal.append({'support': size+2, 'steps': row['steps'],
                        'scalar_gates': row['scalar_gates']})
    return {'supports': [2, 9], 'prefix_mass_cap': 5, 'work': dict(totals),
            'combined_target_sha256': digest.hexdigest(),
            'sharp_transfer_controls': extremal}


def charge(state, support, density):
    return sum(count*density(word) for word, count in profile(state, support).items())


def compact_catalan(word):
    prefix, zeros = tuple(word['prefix']), word['trailing_zeros']
    assert zeros >= 0 and word['width'] == len(prefix)+zeros
    height = 0
    for a in prefix:
        height += a-1
        assert height >= 0
    assert height == zeros
    return prefix


def verify_witness(result, density):
    support = result['support']
    modulus = result['modulus']
    reduce = (lambda x: x) if modulus is None else (lambda x: x % modulus)
    x = tuple(result['finite_word'])
    y = step(x)
    assert y == tuple(result['finite_word_after'])
    assert reduce(charge(y, support, density)-charge(x, support, density)) == result['finite_word_defect']
    assert sum(x) <= result['finite_word_mass_bound']
    before, after = result['catalan_before'], result['catalan_after']
    a, b = compact_catalan(before), compact_catalan(after)
    assert before['width'] == after['width'] <= result['catalan_mass_bound']
    assert reduce(charge(b, support, density)-charge(a, support, density)) == result['catalan_defect']
    assert result['catalan_defect']
    # Additional trailing zero gates are inert once the newly emitted
    # singleton has met a zero. Check that short active prefix exactly.
    active_width = max(len(a), len(b))+2
    work = list(a)+[0]*(active_width-len(a))
    _advance(work)
    expected = b+(0,)*(active_width-len(b))
    assert tuple(work) == expected
    return len(x)+active_width-1


def witness_audit():
    totals, kinds = Counter(), Counter()
    compact_rows = []
    for support in range(1, 8):
        def density(word):
            return (sum((i+1)*a*a for i, a in enumerate(word))
                    +word[0]*word[-1]+int(word[0] == 2)) if any(word) else 0
        for modulus in (None, 2, 4, 6, 17):
            for window in bounded_words(support, 4):
                result = conservation_witness(window, density, modulus=modulus)
                totals['input_windows'] += 1
                if result is None:
                    continue
                totals['witnesses'] += 1
                totals['independent_scalar_gates'] += verify_witness(result, density)
                for key, value in result['work'].items():
                    totals['constructor_'+key] += value
                for event in result['reduction_trace']:
                    kinds[event['kind']] += 1
    for support, mass in ((3, 4), (4, 6), (6, 12)):
        for cycle in compact_cycles(support, mass):
            patterns = set(cycle)
            density = lambda word: int(word in patterns)
            result = next(result for phase in cycle
                          if (result := conservation_witness(phase, density)) is not None)
            verify_witness(result, density)
            compact_rows.append({'cycle_support': support, 'cycle_mass': mass,
                                 'cycle_period': len(cycle), 'witness': result})
    size = 10**100+17
    density = lambda word: word[0]+int(word[0] >= size)
    large = conservation_witness((size, 0, 0, 0), density)
    gates = verify_witness(large, density)
    assert large['catalan_before']['width'] > size
    assert large['full_catalan_materializations'] == 0
    large['independent_scalar_gates'] = gates
    return {'work': dict(totals), 'reduction_events': dict(kinds),
            'compact_cycle_controls': compact_rows, 'huge_mass_control': large}


def same_mass_period_control():
    cycles = []
    for root in ((4, 0, 0, 0), (1, 2, 1, 0)):
        cycle, state = [], root
        while state not in cycle:
            cycle.append(state)
            compact_catalan({'prefix': state, 'trailing_zeros': 0, 'width': 4})
            state = step(state)[:-1]
        assert state == root
        cycles.append(cycle)
    assert list(map(len, cycles)) == [6, 3]
    assert set(cycles[0]).isdisjoint(cycles[1])
    return {'width_and_mass': 4, 'canonical_cycle': cycles[0], 'foreign_cycle': cycles[1],
            'periods': [6, 3], 'scalar_gates': 4*sum(map(len, cycles))}


def main():
    result = {'formal_identities': formal_audit(), 'counterexamples': witness_audit(),
              'equal_mass_period_control': same_mass_period_control(),
              'scope': 'All fixed finite ranges and abelian coefficients are covered by the proof; '
                       'this audit verifies coefficient identities and exact witness construction. '
                       'No canonical period-time lower bound is claimed.'}
    sources = ('local_range_reduction.py', 'local_range_reduction_audit.py',
               'test_local_range_reduction.py', 'local_density.py', 'snaperz.py', 'scalar_counter.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in sources}
    Path('results/all-range-local-conservation.json').write_text(json.dumps(result, indent=2)+'\n')
    print(result['formal_identities']['work'])
    print(result['counterexamples']['work'])
    print('huge control', result['counterexamples']['huge_mass_control']['work'])


if __name__ == '__main__':
    main()
