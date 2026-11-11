"""Paid matrix checks and enormous factored-polynomial readout controls."""

from hashlib import sha256
import json
from math import comb
from pathlib import Path
from random import Random

from even_peak_contraction import lift, step
from mass_prefix import project
from modular_determinant_readout import Jet, double_and_contract, extract, matrix_oracle
from scalar_counter import streaming_count
from snaperz import catalan_number, states, sweep


def snaperz_control(n, even_contraction=False, max_states=128):
    size = (2*(comb(3*(n//2), n//2)//(n+1))-1 if even_contraction else
            2*catalan_number(n)-1)
    if size > max_states:
        return {'width': n, 'construction': 'even_contraction' if even_contraction else 'two_phase',
                'status': 'explicit_matrix_cap', 'required_matrix_states': size,
                'matrix_state_cap': max_states, 'Catalan_states_enumerated': 0}
    if even_contraction:
        all_states = list(states(n-1))
        domain = [x for x in all_states if lift(x) is not None]
        indices = {x: i for i, x in enumerate(domain)}
        transitions = [step(x) for x in domain]
        image = [indices[y] for y, _, _ in transitions]
        signs = [(-1)**q for _, _, q in transitions]
        successor_calls = len(domain)
    else:
        all_states = list(states(n))
        indices = {x: i for i, x in enumerate(all_states)}
        base_image = [indices[sweep(x)] for x in all_states]
        base_signs = [(-1)**x[-1] for x in all_states]
        root = indices[(n,)+(0,)*(n-1)]
        image, signs, _ = double_and_contract(base_image, base_signs, root)
        successor_calls = len(all_states)
    assert len(image) == size
    oracle, matrix_work = matrix_oracle(image, signs, max_states=max_states)
    result = extract(oracle, size, seed=8821)
    assert result['status'] == 'extracted_under_identity'
    ell = result['odd_cycle_length']
    period = ell+1 if even_contraction else (ell+1)//2
    epsilon = int(result['cycle_sign'] == -1)
    reference = streaming_count(n)
    assert period == reference['period'] and epsilon == reference['epsilon']
    return {'width': n, 'construction': 'even_contraction' if even_contraction else 'two_phase',
            'status': 'complete', 'readout': result, 'matrix_work': matrix_work,
            'Catalan_states_enumerated': len(all_states), 'successor_calls': successor_calls,
            'period': period, 'epsilon': epsilon, 'pulses': (1+epsilon)*period-n+1,
            'independent_physical_counter': reference}


def factored_control(sign):
    ell, repeated_even_cycles = 5*((1 << 61)+1), 1 << 80
    cycles = [(ell, sign, 1), (2, 1, repeated_even_cycles), (4, -1, 7)]
    bound = sum(length*multiplicity for length, _, multiplicity in cycles)
    calls = 0

    def oracle(z):
        nonlocal calls
        calls += 1
        f = g = Jet.constant(z.ring, 1)
        for length, edge_sign, multiplicity in cycles:
            power = z**length
            f = f*(1-edge_sign*power)**multiplicity
            g = g*(1-edge_sign*(-1)**length*power)**multiplicity
        return f, g

    result = extract(oracle, bound, seed=8822)
    assert result['odd_cycle_length'] == ell and result['cycle_sign'] == sign
    return {'type': 'supplied factorization arithmetic control, not a Snaperz constructor',
            'cycle_factors': cycles, 'common_zero_order_at_one': repeated_even_cycles,
            'states_or_phases_expanded': 0, 'oracle_calls': calls,
            'known_odd_length': ell, 'readout': result}


def arbitrary_permutations(samples=32):
    rng, rows = Random(8823), []
    for _ in range(samples):
        size = rng.randrange(1, 17)
        image = list(range(size))
        rng.shuffle(image)
        signs = [rng.choice((-1, 1)) for _ in image]
        root, current, period, sign = rng.randrange(size), None, 0, 1
        current = root
        while not period or current != root:
            sign *= signs[current]
            current = image[current]
            period += 1
        target, weights, _ = double_and_contract(image, signs, root)
        oracle, work = matrix_oracle(target, weights)
        result = extract(oracle, len(target), seed=8824)
        assert result['odd_cycle_length'] == 2*period-1 and result['cycle_sign'] == sign
        rows.append({'permutation': image, 'edge_signs': signs, 'root': root,
                     'independent_root_edges_followed': period, 'matrix_work': work, 'readout': result})
    return rows


def growing_root_fibre(m):
    """Every ECO lift of R_(m-1) lies in D_m, without orbit construction."""
    if type(m) is not int or m < 3 or m % 2 == 0:
        raise ValueError('odd reduced width at least three required')
    parent = (m-1,)+(0,)*(m-2)
    children = [(m,)+(0,)*(m-1)]
    children.extend((m-1,)+(0,)*(j-1)+(1,)+(0,)*(m-j-1) for j in range(1, m))
    assert len(set(children)) == m
    for y in children:
        assert project(y, m-1) == parent and lift(y) is not None
    return {'reduced_width': m, 'distinct_children': m, 'projected_width': m-1,
            'orbit_sweeps': 0, 'scope': 'full contracted sector, not a canonical-only fibre claim'}


def main():
    directory = Path(__file__).resolve().parent
    result = {
        'statement': 'Generic root isolation and bounded-precision signed-period readout',
        'all_width_matrix_controls': [snaperz_control(n) for n in range(2, 7)],
        'even_matrix_controls': [snaperz_control(n, True) for n in range(2, 11, 2)],
        'supplied_large_factorizations': [factored_control(s) for s in (-1, 1)],
        'arbitrary_signed_permutations': arbitrary_permutations(),
        'next_deletion_fibres': [growing_root_fibre(m) for m in (3, 5, 7, 31, 101, 1001)],
        'limitations': ['The readout is conditional on the proved determinant identity.',
                       'Explicit matrix controls enumerate their state domains.',
                       'Large-factor controls are supplied algebraic programs, not discovered Snaperz periods.',
                       'No efficient implicit determinant evaluator or recursively closed return family is supplied.'],
    }
    sources = ('modular_determinant_readout.py', 'modular_determinant_audit.py',
               'test_modular_determinant_readout.py', 'even_peak_contraction.py',
               'local_score_obstruction.py', 'mass_prefix.py', 'snaperz.py', 'scalar_counter.py')
    result['source_sha256'] = {name: sha256((directory/name).read_bytes()).hexdigest() for name in sources}
    target = directory/'results/modular-determinant-readout.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'output': str(target),
                      'matrix_controls_complete': sum(r['status'] == 'complete' for r in
                          result['all_width_matrix_controls']+result['even_matrix_controls']),
                      'synthetic': [{'ell': r['known_odd_length'],
                                     'common_zero_order': r['common_zero_order_at_one'],
                                     'element_bits_bound': r['readout']['work']['element_bits_bound'],
                                     'oracle_calls': r['oracle_calls']}
                                    for r in result['supplied_large_factorizations']]}, indent=2))


if __name__ == '__main__':
    main()
