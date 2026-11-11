"""Finite all-q frontier certificate and independent physical window audit."""

from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from scalar_counter import _advance
from snaperz import states
from terminal_boltzmann import compile_polynomials
from terminal_three_barrier import sharp_witnesses
from terminal_three_erasure import diagonal_endpoint, ordinary_visit_count
from terminal_three_windows import (ThreeWindow, WindowQueryLimit, aggregate_polynomial,
                                    construct_interval, count_formula, evaluate_count, run_count)


def frontier_certificate():
    # (phase, depth offset, deficit, prefix, block, tail, input, child, q shift)
    p, b = (1, 2, 0), (2, 0, 1)
    rows = [
        (0, 0, 0, (), b, (), 0, 1, 0),
        (0, 1, 1, (0,), p, (), 2, 2, 0),
        (0, 2, 0, (), p, (1, 1), 1, 0, 1),
        (1, 0, 0, (), p, (), 1, 4, 0),
        (1, 1, 0, (), b, (1,), 0, 5, 0),
        (1, 2, 1, (0,), p, (1,), 2, 3, 1),
        (2, 1, 0, (), p, (1,), 1, 7, 0),
        (2, 2, 0, (), b, (2, 0), 0, 8, 0),
        (2, 3, 1, (0,), p, (1, 1), 2, 6, 1),
    ]
    work = Counter()

    def scan(word, carry):
        emitted = []
        for right in word:
            work['local_pair_checks'] += 1
            if carry == 0:
                left, carry = 0, right
            elif right == 0:
                left, carry = 1, carry - 1
            else:
                left, carry = carry + 1, right - 1
            emitted.append(left)
        return tuple(emitted), carry

    records = []
    for index, (phase, offset, deficit, prefix, block, tail, accepted, child, shift) in enumerate(rows):
        assert len(block) == sum(block) == 3
        assert len(prefix + tail) == offset
        assert len(prefix + tail) - sum(prefix + tail) == deficit
        wanted = 1 - int((offset + phase) % 3 == 0)
        candidates, matches = [], []
        for incoming in range(deficit + 2):
            head, entry = scan(prefix, incoming)
            bulk, leave = scan(block, entry)
            assert leave == entry  # proves arbitrary repetition, not a sampled q
            end, bit = scan(tail, entry)
            output = (head, bulk, end + (bit,))
            candidates.append(dict(input=incoming, bit=bit, output_template=output))
            if bit == wanted:
                matches.append(incoming)
                next_phase, next_offset, next_deficit, a, v, d, *_ = rows[child]
                assert phase == next_phase
                assert offset + 1 == 3 * shift + next_offset
                assert next_deficit == deficit + 1 - incoming
                target = (a, v, v * shift + d)
                # For single-power words UA^qV and XB^qY, equality at q=0,1
                # proves all q by cancellation and AP=PB (see proof).
                for q in (0, 1):
                    assert output[0] + output[1] * q + output[2] == target[0] + target[1] * q + target[2]
                    work['word_cancellation_checks'] += 1
        assert matches == [accepted]
        records.append(dict(index=index, phase=phase, offset=offset, deficit=deficit,
                            template=(prefix, block, tail), next_bit=wanted, accepted_input=accepted,
                            child=child, q_increment=shift, candidates=candidates))
    # The third phase starts with the sole input one giving terminal one.
    assert rows[6][3] + rows[6][5] == (1,)
    return dict(rows=records, work=dict(work), phase_seeds=[0, 3, 6], phase_two_initial_input=1)


def audit():
    certificate = frontier_certificate()
    short_work, short_rows = Counter(), []
    for k in range(1, 6):
        compiled = compile_polynomials(k)
        for name, value in compiled.work.items():
            if name == 'peak_live_frontier_cells':
                short_work[name] = max(short_work[name], value)
            else:
                short_work[name] += value
        for c in range(3):
            window = ThreeWindow(k, c, 1)
            expected = {j: a for j, a in enumerate(compiled.polynomial(window.word())) if a}
            assert expected == window.polynomial()
            short_rows.append(dict(word=window.word(), polynomial=expected))

    witness_work = Counter()
    witnesses = dict(enumerate(sharp_witnesses(10, witness_work), 1))
    physical, extremizers = Counter(), []
    for n in range(11):
        counts, two_runs, all_runs = Counter(), Counter(), Counter()
        sharp_two, sharp_all = [], []
        for source in states(n):
            physical['states'] += 1
            physical['generated_coordinates'] += n
            x, bits = list(source), []
            for t in range(n + 3):
                bits.append(x[-1] if x else 0)
                if t < n + 2:
                    _advance(x)
                    physical['sweeps'] += 1
                    physical['gates'] += max(0, n - 1)
            lengths = {}
            for ones in (1, 2):
                for c in range(3):
                    window = ThreeWindow(n + 3, c, ones)
                    length = next((i for i, bit in enumerate(bits) if bit != window.bit(i)), len(bits))
                    lengths[ones, c] = length
                    for k in range(1, length + 1):
                        counts[ones, c, k] += 1
            l_two, l_all = max(lengths[2, c] for c in range(3)), max(lengths.values())
            two_runs[l_two] += 1
            all_runs[l_all] += 1
            if n and l_two == n + 1:
                sharp_two.append(source)
            if n and l_all == n + 1:
                sharp_all.append(source)
        for k in range(1, n + 4):
            for ones in (1, 2):
                for c in range(3):
                    assert ThreeWindow(k, c, ones).count(n) == counts[ones, c, k]
                    physical['phase_count_comparisons'] += 1
            for both, observed in ((False, two_runs), (True, all_runs)):
                assert run_count(n, k, both) == observed[k]
                physical['run_count_comparisons'] += 1
        if n:
            assert sharp_two == [witnesses[n]]
            assert len(sharp_all) == (2 if n in (2, 4) else 1)
            extremizers.append(dict(width=n, two_one=sharp_two, all_nonconstant=sharp_all))

    interval_work, interval_reference = Counter(), Counter()
    interval_cases = 0
    for k in range(1, 13):
        for c in range(3):
            window = ThreeWindow(k, c)
            for m in range(6):
                for prefix in states(m):
                    if window.deficit and prefix and prefix[-1]:
                        continue
                    result = construct_interval(window, prefix, work=interval_work)
                    x, visits = list(result['source']), 0
                    for t in range(k):
                        assert (x[-1] if x else 0) == window.bit(t)
                        if t + 1 < k:
                            _advance(x)
                            visits += x[-1] if x else 0
                            interval_reference['sweeps'] += 1
                            interval_reference['gates'] += max(0, len(x) - 1)
                    assert tuple(x) == result['endpoint']
                    assert visits == result['terminal_visits']
                    interval_cases += 1

    generic_controls = []
    for k in (16, 64, 127):
        for c in range(3):
            window = ThreeWindow(k, c)
            generic = compile_polynomials(k, target=window.word())
            assert generic.coefficients == {window.word(): {window.deficit: 1}}
            assert {i: a for i, a in enumerate(generic.polynomial(window.word())) if a} == window.polynomial()
            generic_controls.append(dict(length=k, phase=c, generic_work=generic.work,
                                         closed_polynomial=window.polynomial()))

    # Symbolic huge-width queries neither build the state nor its enormous
    # probability denominator. The old diagonal identity is an independent control.
    n = 10 ** 100 + 17
    window, expected = ThreeWindow(n + 1, n % 3), diagonal_endpoint(n)
    tail = window.balanced_tail()
    indices = list(range(8)) + [n // 2] + list(range(n - 8, n))
    assert all(tail.at(i) == expected.at(i) for i in indices)
    assert window.count(n) == 1 and window.clock == n
    assert window.terminal_visits == ordinary_visit_count(n)
    assert window.critical().numerator == 3 and window.critical().quarters == n + 1
    cap_results = []
    for query in (window.word, window.critical().fraction,
                  lambda: construct_interval(window, ()), lambda: ThreeWindow(3, 0).count(n)):
        try:
            query()
        except (WindowQueryLimit, ValueError) as error:
            cap_results.append(str(error))
        else:
            raise AssertionError('huge explicit output unexpectedly materialized')
    for k in range(2, 100):
        polynomial = aggregate_polynomial(k)
        for z in (Fraction(1, 5), Fraction(1, 4)):
            assert sum(a * z ** e for e, a in polynomial.items()) == z ** (k - 1) * (1 + z)

    return dict(status='verified', all_q_frontier_certificate=certificate,
                one_one_short_certificate=short_rows, short_certificate_work=dict(short_work),
                physical_work=dict(physical), extremizers=extremizers,
                sharp_witness_constructor_work=dict(witness_work),
                interval_cases=interval_cases, interval_constructor_work=dict(interval_work),
                interval_reference_work=dict(interval_reference), generic_controls=generic_controls,
                huge_query=dict(width=n, length=n + 1, phase=n % 3, count=1, clock=n,
                                visits=window.terminal_visits, parity=window.terminal_visits % 2,
                                probability_numerator=3, probability_quarters=n + 1,
                                tail_first=[tail.at(i) for i in range(8)],
                                tail_last=[tail.at(i) for i in range(n - 8, n)],
                                coordinate_checks=len(indices), explicit_caps=cap_results),
                limitations=['full Catalan-domain counts, not canonical orbit frequencies',
                             'ordinary source reconstruction remains literal and charged',
                             'these intervals last at most the physical width',
                             'no closed law for arbitrary terminal words',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result, source = audit(), Path(__file__).parent
    names = ('terminal_three_windows.py', 'terminal_three_windows_audit.py',
             'test_terminal_three_windows.py', 'terminal_boltzmann.py',
             'terminal_three_barrier.py', 'terminal_three_erasure.py', 'snaperz.py',
             'scalar_counter.py', 'arithmetic_return_family.py')
    result['source_sha256'] = {name: sha256((source / name).read_bytes()).hexdigest() for name in names}
    destination = source / 'results' / 'terminal-three-windows.json'
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=result['status'], physical=result['physical_work'],
                          intervals=result['interval_cases'], result=str(destination)), sort_keys=True))
