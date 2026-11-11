"""Independent finite controls for the free-group rank obstruction.

Literal matrix and word calculations test the certificate arithmetic and
scope. They do not prove the external periodic-conjugacy theorem. Large
canonical periods are independently traversed and fully charged here.
"""

import hashlib
from itertools import product
import json
from math import factorial
from pathlib import Path

from free_word_period import period_rank_certificate, shared_rank_certificate
from snaperz import states, sweep
from sweep_tail_group import tail_sweep


def matrix_product(a, b, d):
    return tuple(sum(a[d*i+k]*b[d*k+j] for k in range(d)) % 3
                 for i in range(d) for j in range(d))


def determinant(a, d):
    if d == 1:
        return a[0] % 3
    if d == 2:
        return (a[0]*a[3]-a[1]*a[2]) % 3
    return (a[0]*(a[4]*a[8]-a[5]*a[7])
            -a[1]*(a[3]*a[8]-a[5]*a[6])
            +a[2]*(a[3]*a[7]-a[4]*a[6])) % 3


def matrix_controls():
    all_orders = {0: {1}}
    invertible = candidates = multiplications = 0
    for d in range(1, 4):
        identity = tuple(int(i == j) for i in range(d) for j in range(d))
        orders = set()
        for matrix in product(range(3), repeat=d*d):
            candidates += 1
            if not determinant(matrix, d):
                continue
            invertible += 1
            current = identity
            for order in range(1, 11233):
                current = matrix_product(current, matrix, d)
                multiplications += 1
                if current == identity:
                    orders.add(order)
                    break
            else:
                raise AssertionError('invertible small matrix did not return')
        all_orders[d] = orders
    comparisons = 0
    for period in range(1, 101):
        claimed = period_rank_certificate(period)['least_mod_three_matrix_dimension']
        for d in range(4):
            exists = any(order % period == 0 for order in all_orders[d])
            assert exists == (claimed <= d), (period, d, claimed)
            comparisons += 1
    return dict(matrix_candidates=candidates, invertible_matrices=invertible,
                matrix_products=multiplications, exact_dimension_comparisons=comparisons,
                element_orders={str(d): sorted(v) for d, v in all_orders.items()})


def reduced(word):
    answer = []
    for letter in word:
        if answer and answer[-1] == -letter:
            answer.pop()
        else:
            answer.append(letter)
    return tuple(answer)


def inverse(word):
    return tuple(-letter for letter in reversed(word))


def substitute(word, images):
    return reduced(letter for source in word
                   for letter in (images[source-1] if source > 0
                                  else inverse(images[-source-1])))


def conjugacy_key(word):
    word = reduced(word)
    while len(word) >= 2 and word[0] == -word[-1]:
        word = word[1:-1]
    return min(word[i:]+word[:i] for i in range(len(word))) if word else ()


def reduced_words(rank, max_length):
    frontier, answer = [()], [()]
    letters = tuple(range(1, rank+1))+tuple(range(-rank, 0))
    for _ in range(max_length):
        frontier = [w+(a,) for w in frontier for a in letters if not w or w[-1] != -a]
        answer.extend(frontier)
    return tuple(answer)


def word_controls(max_width=7):
    words = reduced_words(2, 4)
    # Ordinary conjugacy merges states; a fresh fixed marker separates them.
    assert len({conjugacy_key(w) for w in words}) < len(words)
    assert len({conjugacy_key(w+(3,)) for w in words}) == len(words)
    marker_checks = 0
    for images in (((2,), (1,)), ((1, 2), (2,)), ((-1,), (2,))):
        for w in words:
            marked = substitute(w+(3,), images+((3,),))
            expected = substitute(w, images)+(3,)
            assert conjugacy_key(marked) == conjugacy_key(expected)
            marker_checks += 1

    pairs = tuple(product(reduced_words(2, 2), repeat=2))
    def encode_pair(pair):
        return pair[0]+(3,)+pair[1]+(4,)
    assert len({conjugacy_key(encode_pair(pair)) for pair in pairs}) == len(pairs)
    tuple_checks = 0
    for images in (((2,), (1,)), ((1, 2), (2,)), ((-1,), (2,))):
        for pair in pairs:
            marked = substitute(encode_pair(pair), images+((3,), (4,)))
            expected = encode_pair(tuple(substitute(w, images) for w in pair))
            assert conjugacy_key(marked) == conjugacy_key(expected)
            tuple_checks += 1

    # Order-q automorphism on q-1 generators. Its extra orbit element
    # is the inverse product of all generators, not another basis letter.
    cyclic_checks, controls = 0, []
    for q in range(2, 12):
        rank = q-1
        images = tuple((i+1,) for i in range(1, rank))+(inverse(tuple(range(1, q))),)
        orbit, current = [], (1,)
        for _ in range(q):
            orbit.append(current)
            current = substitute(current, images)
        assert current == (1,)
        assert len({conjugacy_key(w) for w in orbit}) == q
        for w in reduced_words(rank, 2):
            current = w
            for _ in range(q):
                current = substitute(current, images)
            assert current == w
            cyclic_checks += 1
        bound = period_rank_certificate(q)['conjugacy_encoding_rank_at_least']
        assert bound <= rank
        controls.append(dict(period=q, explicit_free_group_rank=rank, necessary_rank=bound))

    domain_count = generator_checks = generator_table_gates = 0
    for width in range(3, max_width+1):
        domain = tuple(states(width))
        labels = {state: i+1 for i, state in enumerate(domain)}
        domain_count += len(domain)
        for action, gates in ((sweep, width-1), (tail_sweep, width-2)):
            table = tuple(labels[action(x)] for x in domain)
            generator_table_gates += gates*len(domain)
            # Compose basis permutation with inner conjugation by letter 1.
            images = tuple(reduced((1, target, -1)) for target in table)
            for i, target in enumerate(table, 1):
                assert conjugacy_key(substitute((i,), images)) == (target,)
                generator_checks += 1

    # Infinite-order automorphism inducing a five-cycle on conjugacy classes.
    images = tuple((1, i % 5+1, -1) for i in range(1, 6))
    current = (1,)
    for _ in range(5):
        current = substitute(current, images)
    assert current != (1,) and conjugacy_key(current) == (1,)
    assert len(current) == 11
    return dict(marker_input_words=len(words), marker_equivariance_checks=marker_checks,
                marker_input_pairs=len(pairs), tuple_equivariance_checks=tuple_checks,
                cyclic_automorphism_word_checks=cyclic_checks,
                cyclic_automorphisms=controls,
                supplied_basis_models_catalan_states=domain_count,
                supplied_basis_models_generator_checks=generator_checks,
                supplied_basis_models_table_gates=generator_table_gates,
                supplied_basis_models_enumerate_domain=True,
                infinite_order_control_after_five_steps=current)


def canonical_controls():
    results = []
    for width in (3, 4, 16, 35, 50, 69):
        root = (width,)+(0,)*(width-1)
        current, terminal = root, 0
        for elapsed in range(1, 2_000_001):
            terminal += current[-1]
            current = sweep(current)
            if current == root:
                break
        else:
            raise AssertionError('independent canonical audit exhausted its cap')
        cert = period_rank_certificate(elapsed)
        results.append(dict(width=width, literal_period=elapsed, terminal_visits=terminal,
                            literal_sweeps=elapsed, literal_gates=(width-1)*elapsed,
                            rank_certificate=cert))
    assert results[-2]['literal_period'] == 439822
    assert results[-1]['literal_period'] == 1125011
    return results


def nonperiodic_control():
    images = ((1, 2), (2,))
    current = (1,)
    for time in range(31):
        assert current == (1,)+(2,)*time
        current = substitute(current, images)
    q = 10**60+7
    for time in (0, 1, q-1, q, q+1, 10**100):
        assert (time+q) % q == time % q
        assert time+q != time
    return dict(literal_word_steps=31, supplied_decoder_period=q,
                finite_latent_orbit=False, snaperz_period_discovered=False,
                giant_words_materialized=False)


def audit():
    here = Path(__file__).resolve().parent
    sources = ('free_word_period.py', 'free_word_period_audit.py',
               'test_free_word_period.py', 'free-word-period-obstruction.md',
               'sweep_tail_group.py', 'gate_group.py', 'snaperz.py')
    for degree in range(5, 201):
        assert factorial(degree)//2 > 3**(degree-2)
    return dict(
        external_theorem='Handel--Mosher, Subgroup decomposition Part II, Theorem 4.1',
        external_source='https://arxiv.org/pdf/1302.2379',
        matrix_controls=matrix_controls(), word_controls=word_controls(),
        canonical_controls=canonical_controls(),
        shared_certificates=[shared_rank_certificate(n) for n in (5, 6, 7, 11, 16, 50, 69, 128, 512)],
        literal_factorial_checks=196, nonperiodic_escape=nonperiodic_control(),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in sources},
        limitations=[
            'The external periodic-conjugacy theorem is not proved by finite controls.',
            'Matrix-order feasibility does not construct a free-group realization.',
            'Known canonical periods are independently traversed, not accelerated.',
            'Shared uniform rank bounds are not canonical-only counting bounds.',
            'No general counting lower bound or exponential canonical-period growth is proved.',
            'Arithmetic operation counts are not bit-operation or runtime estimates.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
