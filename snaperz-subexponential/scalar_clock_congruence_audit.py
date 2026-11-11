"""Short, charged scalar-clock certificates; no orbit enumeration."""

from collections import Counter
import hashlib
from itertools import accumulate
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from scalar_clock_congruence import (integer_valued_degree_bound, interior_witness,
                                     linear_clock_target, section_witness)
from snaperz import sweep
from template_synthesis import prefix_color


def digest(state):
    return hashlib.sha256(json.dumps(state, separators=(',', ':')).encode()).hexdigest()


def root_lengths(state):
    """Syntactically certify the root-append membership construction."""
    lengths, start = [], 0
    while start < len(state):
        width = state[start]
        assert width > 0 and start + width <= len(state)
        assert not any(state[start + 1:start + width])
        lengths.append(width)
        start += width
    return lengths


def clock_certificate(target, predicted, work, retain_state=False):
    assert sum(target) == len(target)
    assert all(mass >= i for i, mass in enumerate(accumulate(target), 1))
    assert prefix_color(target[:3]) == second_color(target) == 0
    lengths = root_lengths(target)
    work['constructor_coordinates_checked'] += len(target)
    state, terminal_word = target, []
    for elapsed in range(1, predicted + 1):
        after = inverse_sweep(state)
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state) - 1
        assert sweep(after) == state
        work['forward_verification_sweeps'] += 1
        work['forward_verification_gates'] += len(state) - 1
        assert after[-1] == int(elapsed == predicted)
        terminal_word.append(str(after[-1]))
        state = after
    row = {'width': len(target), 'predicted_clock': predicted, 'verified_first_hit': predicted,
           'target_sha256': digest(target), 'endpoint_sha256': digest(state),
           'root_block_count': len(lengths), 'terminal_word_sha256':
           hashlib.sha256(''.join(terminal_word).encode()).hexdigest()}
    if retain_state:
        row.update({'target': target, 'endpoint': state, 'root_blocks': lengths,
                    'positive_time_terminal_word': ''.join(terminal_word)})
    return row


def audit(section_widths=None, interior_widths=None, linear_runs=None):
    if section_widths is None:
        section_widths = (*range(7, 65), 100, 256, 1000)
    if interior_widths is None:
        interior_widths = (9, 10, 13, 14, 21, 22, 37, 100, 1000)
    if linear_runs is None:
        linear_runs = (*range(3, 65), 128, 1000)
    work, sections, interiors, controls = Counter(), [], [], []
    classifier = ErasureClassifier()
    for n in section_widths:
        left, right, clocks = section_witness(n)
        assert all((a - b) % 2 == 0 for a, b in zip(left, right))
        assert (clocks[0] - clocks[1]) % 2 == 1
        pair = [clock_certificate(x, q, work, n <= 14) for x, q in zip((left, right), clocks)]
        if n <= 14:
            assert classifier.classify(left)[0] == classifier.classify(right)[0] == 0
        sections.append({'width': n, 'coordinate_modulus': 2, 'clock_parities': [q % 2 for q in clocks],
                         'witnesses': pair})
    for n in interior_widths:
        modulus = integer_valued_degree_bound(n)
        left, right, clocks = interior_witness(n, modulus)
        assert all((a - b) % modulus == 0 for a, b in zip(left, right))
        assert (clocks[0] - clocks[1]) % 2 == 1
        pair = [clock_certificate(x, q, work, n <= 14) for x, q in zip((left, right), clocks)]
        if n <= 14:
            assert classifier.classify(left)[0] == classifier.classify(right)[0] == 0
        interiors.append({'width': n, 'coordinate_modulus': modulus,
                          'integer_valued_degree_lower_bound': modulus, 'witnesses': pair})
    for trailing in linear_runs:
        target = linear_clock_target(trailing)
        row = clock_certificate(target, 2 * trailing + 7, work, len(target) <= 14)
        row['trailing_ones'] = trailing
        controls.append(row)
    return {'scope': 'erodible joint-root-color scalar clocks; no canonical-only or general counting-time lower bound',
            'section_parity_pairs': sections, 'interior_residue_pairs': interiors,
            'linear_clock_controls': controls, 'literal_verification_work': dict(work),
            'independent_small_membership_work': classifier.statistics(),
            'hash_encoding': 'state: SHA256 of compact JSON list; terminal word: SHA256 of ASCII bits',
            'limitations': ['integer/odd-denominator arithmetic, not arbitrary rational or piecewise formulas',
                            'integer-valued degree bound requires integer values on the entire integer lattice',
                            'all witness clocks are short; no hard canonical wait is solved',
                            'large-width erodibility uses syntactic root appending, not an uncharged traversal']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
