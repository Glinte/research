"""Independent checks for nonlinear autonomy and the explicit profile collisions."""

from collections import Counter
from itertools import permutations, product
from math import comb
from pathlib import Path
import hashlib
import json

from local_autonomy import decode_profile, profile_collision, twisted_peel_certificate
from local_density import bounded_words
from scalar_counter import _advance
from snaperz import states


def step(state):
    values = list(state)+[0]
    _advance(values)
    return tuple(values)


def windows(state, support):
    result = Counter()
    for start in range(1-support, len(state)):
        word = tuple(state[i] if 0 <= i < len(state) else 0
                     for i in range(start, start+support))
        if any(word):
            result[word] += 1
    return result


def normalized_windows(state, support):
    return {word: count for word, count in windows(state, support).items() if word[0]}


def catalan(state):
    surplus = 0
    for value in state:
        surplus += value-1
        if surplus < 0:
            return False
    return surplus == 0


def twisted_audit():
    totals, digest = Counter(), hashlib.sha256()
    for support in range(2, 10):
        for prefix in bounded_words(support-1, 5):
            for u, v in ((0, 1), (2, 0), (1, 4)):
                row = twisted_peel_certificate(prefix, u, v)
                actual = Counter()
                count = row['transfers']
                for j, item in enumerate(row['steps']):
                    power = count-1-j
                    for sign, source in item['defect_terms']:
                        for word, multiplicity in normalized_windows(step(source), support).items():
                            actual[(word, power)] += sign*multiplicity
                        for word, multiplicity in normalized_windows(source, support).items():
                            actual[(word, power+1)] -= sign*multiplicity
                        totals['independent_scalar_gates'] += len(source)
                assert {key: value for key, value in actual.items() if value} == row['target']
                totals['identities'] += 1
                totals['transfers'] += count
                digest.update(json.dumps((prefix, u, v, count)).encode())
    return {'supports': [2, 9], 'prefix_mass_cap': 5, 'work': dict(totals),
            'ordered_input_sha256': digest.hexdigest()}


def separation_audit():
    embedding_checks, sum_checks, gates = 0, 0, 0
    for support in range(1, 7):
        for width in range(6):
            head = support+width+2
            root = (head,)+(0,)*(head-1)
            root_after = step(root)
            gates += len(root)
            for word in bounded_words(width, 5):
                embedded = (head,)+(0,)*(support+1)+word+(0,)*sum(word)
                assert catalan(embedded)
                assert windows(embedded, support) == windows(root, support)+windows(word, support)
                assert windows(step(embedded), support) == windows(root_after, support)+windows(step(word), support)
                gates += len(embedded)+len(word)
                embedding_checks += 2
        if support <= 4:
            words = list(bounded_words(3, 3))
            for x in words:
                for y in words:
                    combined = x+(0,)*(support+1)+y
                    assert windows(combined, support) == windows(x, support)+windows(y, support)
                    assert windows(step(combined), support) == windows(step(x), support)+windows(step(y), support)
                    gates += len(combined)+len(x)+len(y)
                    sum_checks += 2
    return {'separated_Catalan_profile_equalities': embedding_checks,
            'monoid_additivity_profile_equalities': sum_checks, 'scalar_gates': gates}


def finite_factor_audit():
    checked, autonomous = 0, 0
    for size in range(1, 6):
        for permutation in permutations(range(size)):
            for values in product(range(3), repeat=size):
                following, valid = {}, True
                for i, value in enumerate(values):
                    target = values[permutation[i]]
                    if value in following and following[value] != target:
                        valid = False
                        break
                    following[value] = target
                checked += 1
                if valid:
                    autonomous += 1
                    assert len(set(following.values())) == len(following)
                    assert set(following) == set(following.values())
    return {'source_sizes': [1, 5], 'summary_alphabet_size': 3,
            'permutation_summary_pairs': checked, 'autonomous_pairs': autonomous,
            'all_autonomous_image_updates_bijective': True}


def verify_collision(width, support):
    row = profile_collision(width, support)
    x, y = row['inputs']
    ax, ay = row['outputs']
    assert all(catalan(word) for word in (x, y, ax, ay))
    assert step(x) == ax+(0,) and step(y) == ay+(0,)
    assert windows(x, support) == windows(y, support)
    px, py = windows(ax, support), windows(ay, support)
    assert px != py
    marker = row['distinguishing_window']
    assert abs(px[marker]-py[marker]) == 1
    return {'width': width, 'support': support, 'distinguishing_window': marker,
            'output_multiplicities': (px[marker], py[marker]),
            'scalar_gates': 2*width, 'constructor_source_sweeps': 0}


def collision_audit():
    checks, gates, digest = 0, 0, hashlib.sha256()
    for width in range(3, 51):
        for support in range(1, width-1):
            result = verify_collision(width, support)
            checks += 1
            gates += result['scalar_gates']
            digest.update(json.dumps(result).encode())
    large = verify_collision(10000, 17)
    # A fixed-width exception to any stronger additive-autonomy assertion:
    # on C_2, the sum of squares alternates between two and four.
    square_control = []
    for x in ((2, 0), (1, 1)):
        y = step(x)[:-1]
        square_control.append((sum(a*a for a in x), sum(a*a for a in y)))
    assert square_control == [(4, 2), (2, 4)]
    return {'widths': [3, 50], 'all_supports_through_n_minus_two': True,
            'cases': checks, 'scalar_gates': gates,
            'ordered_checks_sha256': digest.hexdigest(), 'large_control': large,
            'width_two_sum_of_squares_autonomous_control': square_control,
            'small_example': profile_collision(5, 3)}


def decoder_audit():
    totals, rows, digest = Counter(), [], hashlib.sha256()
    for width in range(1, 12):
        seen, recoveries, two_core = set(), 0, 0
        for state in states(width):
            assert state not in seen and catalan(state)
            seen.add(state)
            for support in {max(1, width-1), width}:
                counts = windows(state, support)
                assert decode_profile(counts, width) == state
                recoveries += 1
                digest.update(bytes((width, support))+bytes(state))
                if support == width-1 and max(map(sum, counts)) == width-1:
                    cores = set()
                    for word in counts:
                        if sum(word) != width-1:
                            continue
                        positions = [i for i, value in enumerate(word) if value]
                        cores.add(word[positions[0]:positions[-1]+1])
                    assert len(cores) <= 2
                    two_core += len(cores) == 2
        assert len(seen) == comb(2*width, width)//(width+1)
        expected_two = comb(2*(width-2), width-2)//(width-1)-1 if width >= 3 else 0
        assert two_core == expected_two
        totals['Catalan_states'] += len(seen)
        totals['exact_reconstructions'] += recoveries
        totals['two_candidate_profiles'] += two_core
        rows.append({'width': width, 'states': len(seen),
                     'reconstructions': recoveries, 'two_candidate_profiles': two_core})
    return {'widths': [1, 11], 'work': dict(totals), 'rows': rows,
            'decoded_inputs_sha256': digest.hexdigest(),
            'source_sweeps': 0, 'profile_source': 'independent padded-window enumeration'}


def main():
    result = {'twisted_identities': twisted_audit(), 'separation': separation_audit(),
              'finite_factor_lemma': finite_factor_audit(), 'profile_collisions': collision_audit(),
              'sharp_threshold_decoder': decoder_audit(),
              'scope': 'Uniform additive summaries with arbitrary autonomous updates; '
              'no canonical period-time lower bound or approximate-prediction claim.'}
    sources = ('local_autonomy.py', 'local_autonomy_audit.py', 'test_local_autonomy.py',
               'local_range_reduction.py', 'local_density.py', 'snaperz.py', 'scalar_counter.py')
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in sources}
    Path('results/local-autonomy.json').write_text(json.dumps(result, indent=2)+'\n')
    print('twisted', result['twisted_identities']['work'])
    print('separation', result['separation'])
    print('factors', result['finite_factor_lemma'])
    print('collisions', result['profile_collisions']['cases'], result['profile_collisions']['scalar_gates'])
    print('decoder', result['sharp_threshold_decoder']['work'])


if __name__ == '__main__':
    main()
