"""Independent scalar and moving-payload checks of canonical extensions."""
from collections import Counter
from pathlib import Path
import hashlib
import json

from canonical_root_extension import WordFactory, extend_canonical
from payload_record_audit import physical_step
from scalar_counter import _advance


def walk_audit():
    work, compilation = Counter(), Counter()
    for maximum in range(1, 6):
        # Every central walk of at most ten steps; no zero height or fall/stay.
        stack = [((maximum,), 1)]
        while stack:
            center, previous_delta = stack.pop()
            if center[-1] == maximum:
                heights = (tuple(range(maximum+1))+center[1:]
                           +tuple(range(maximum-1, -1, -1)))
                p, n = len(heights)-1, maximum+1
                word = tuple(int(h == maximum) for h in heights[:-1])
                f = WordFactory(compilation)
                result = extend_canonical(n, f.from_bits(word), f)
                j, parity, bits = 1, 0, []
                for t in range(2*p+1):
                    r, s = heights[t % p], heights[(t+1) % p]
                    parity ^= word[t % p]
                    assert int(j == n) == parity
                    bits.append(int(j == n))
                    if s == r+1 and j == r:
                        root_hit = (r == 0 and j == 0)
                        assert (result is not None) == root_hit
                        if root_hit:
                            assert t == result.multiplier*p
                            assert result.word.materialize(t+1) == (0,)+tuple(bits[:-1])
                            work['successful_walks'] += 1
                            work['double_lap_walks'] += result.multiplier == 2
                        else:
                            work['nonroot_first_exceptions'] += 1
                        break
                    # Independent elementary payload table.
                    if s == r-1:
                        if j == r:
                            j = r-1
                    elif s == r:
                        if j == r:
                            j = r+1
                        elif j == r+1:
                            j = r
                    else:
                        if j in (r, r+1):
                            j = r+2
                        elif j == r+2:
                            j = r+1
                    work['payload_steps'] += 1
                else:
                    raise AssertionError('no first exception within two laps')
                work['walks'] += 1
            if len(center) <= 10:
                for delta in (-1, 0, 1):
                    new = center[-1]+delta
                    if 1 <= new <= maximum and not (previous_delta == -1 and delta == 0):
                        stack.append((center+(new,), delta))
    return {'maximum_heights': [1, 5], 'central_step_cap': 10,
            'work': dict(work), 'compilation_work': dict(compilation),
            'scope': 'All enumerated abstract walks; no Catalan realization assumed.'}


def canonical(n, work, cap=1000000):
    a, word, exceptional = [n]+[0]*(n-1), bytearray(), 0
    for _ in range(cap):
        word.append(a[-1])
        before = tuple(a) if n <= 18 else None
        _advance(a)
        work['scalar_sweeps'] += 1
        work['scalar_gates'] += n-1
        r = n-1
        while not a[r]:
            r -= 1
            work['rightmost_scan_coordinates'] += 1
        work['rightmost_scan_coordinates'] += 1
        changed = r > 0 and a[r] == 1 and a[r-1] >= 2
        exceptional += changed
        if before is not None:
            assert (physical_step(before, work) != tuple(a)) == changed
            work['direct_physical_discrepancy_checks'] += 1
        if a[0] == n:
            return bytes(word), exceptional
    raise RuntimeError(f'width {n} did not complete within the explicit sweep cap')


def canonical_audit():
    work, compilation, rows = Counter(), Counter(), []
    previous, previous_n = None, None
    for n in range(2, 41):
        word, exceptional = canonical(n, work)
        row = {'width': n, 'period': len(word), 'terminal_visits': sum(word),
               'exceptional_sources': exceptional,
               'terminal_sha256': hashlib.sha256(word).hexdigest()}
        if previous is not None:
            f = WordFactory(compilation)
            source = f.from_bits(previous)
            result = extend_canonical(previous_n, source, f)
            assert (result is not None) == (exceptional == 1)
            work['adjacent_width_criteria'] += 1
            if previous_n % 2 == 0:
                assert source.summary.max_run == 1
                assert (result is not None) == (source.summary.ones in (1, 2))
            else:
                assert (result is not None) == (source.summary.runs == 1)
                if result is not None:
                    assert source.summary.ones % 2 == 0
            if result is not None:
                assert result.word.materialize(len(word)) == tuple(word)
                assert (result.period, result.terminal_visits) == (len(word), sum(word))
                row['extension_from_previous'] = {
                    'multiplier': result.multiplier, 'pulse_count': result.pulses,
                    'output_program_nodes': result.word.dag_size()}
                work['complete_extension_word_checks'] += 1
        previous, previous_n = word, n
        rows.append(row)
    return {'widths': [2, 40], 'per_width_sweep_cap': 1000000,
            'direct_physical_check_widths': [2, 18],
            'work': dict(work), 'compilation_work': dict(compilation), 'rows': rows}


def abstract_chain_audit():
    rows, work = [], Counter()
    # Extremal algebraic cases of the chain proof. These are abstract words.
    for n in range(4, 21, 2):
        for visits, d in ((1, None), (2, 2), (2, 4), (2, 6), (2, 100)):
            f = WordFactory(work)
            if visits == 1:
                w = f.from_runs([(0, n-1), (1, 1), (0, n-2)])
                expected = 2
            else:
                w = f.from_runs([(0, n-1), (1, 1), (0, d-1), (1, 1), (0, n-2)])
                expected = 4 if d == 2 else 6 if d == 4 else 2
            width, multipliers = n, []
            while len(multipliers) <= 6:
                result = extend_canonical(width, w, f)
                if result is None:
                    break
                multipliers.append(result.multiplier)
                width, w = result.width, result.word
            assert len(multipliers) == expected
            assert multipliers.count(2) <= 1
            rows.append({'width': n, 'visits': visits, 'gap': d,
                         'successful_extensions': len(multipliers),
                         'multipliers': multipliers})
    return {'scope': 'Abstract ramp words; six-step examples are not claimed canonical.',
            'work': dict(work), 'rows': rows}


def huge_word_audit():
    work, n, p = Counter(), 16, 10**100+466
    f = WordFactory(work)
    word = f.from_runs([(0, n-1), (1, 1), (0, p-2*n+1), (1, 1), (0, n-2)])
    one = extend_canonical(n, word, f)
    two = extend_canonical(n+1, one.word, f)
    assert (one.period, two.period) == (p+1, p+2)
    assert (one.terminal_visits, two.terminal_visits) == (p-30, (p-30)//2)
    assert extend_canonical(n+2, two.word, f) is None
    queries = {0, 15, 16, 17, 18, p-16, p-15, p-14, p, p+1}
    for index in queries:
        if index < one.period:
            assert one.word.bit_at(index) == int(16 <= index < p-14)
        if index < two.period:
            assert two.word.bit_at(index) == int(17 <= index < p-13 and (index-17) % 2 == 0)
    return {'scope': 'Synthetic word, not the actual width-16 canonical history.',
            'source_period': p, 'output_periods': [one.period, two.period],
            'output_visits': [one.terminal_visits, two.terminal_visits],
            'output_dag_sizes': [one.word.dag_size(), two.word.dag_size()],
            'work': dict(work), 'source_or_larger_sweeps': 0}


def main():
    result = {'height_walks': walk_audit(), 'canonical': canonical_audit(),
              'abstract_chains': abstract_chain_audit(), 'huge_word': huge_word_audit()}
    names = ['canonical_root_extension.py', 'test_canonical_root_extension.py',
             'canonical_root_extension_audit.py', 'scalar_counter.py',
             'payload_record_audit.py']
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in names}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
