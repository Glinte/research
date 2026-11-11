"""Independent checks of the reflection bridge and double-one adapter."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from arithmetic_return_family import Family, exchange, inverse_sweep
from binary_exchange_inverse import inverse_exchange
from binary_mass_retiming import retiming_word_fast
from crossing_duality import retiming_word
from cut_reflection import contact_conjugator, reflection
from double_one_return import double_one_return, two_zero_phase
from quadratic_five_cell import macro_summary
from reflection_bridge import contact_reflection_diagonal, suffix_triangle, tail_suffix_triangle
from reflection_fixed_points import ReflectionTable
from return_program_search import undo_exchange
from snaperz import states, sweep
from test_double_one_return import prefix_return, replay
from test_family_reversal import compositions


def contact_gates(x):
    """Gate count in the original F recursion, excluding coordinate scans."""
    if len(x) <= 1:
        return 0
    mass = 0
    for k, a in enumerate(x, 1):
        mass += a
        if mass == k and k < len(x):
            return contact_gates(x[:k]) + contact_gates(x[k:])
    inner = (x[0] - 1,) + x[1:-1]
    return contact_gates(inner) + max(0, len(inner) - 1)


def bridge():
    checks, work, fast, reference = Counter(), Counter(), Counter(), Counter()
    rows, digest, table = [], sha256(), ReflectionTable(10)
    for n in range(1, 11):
        fixed = 0
        for x in states(n):
            f = contact_conjugator(x)
            k = contact_reflection_diagonal(x, work)
            assert k == reflection(x)
            d = retiming_word_fast(x, fast)
            assert d == retiming_word(x, reference)
            assert suffix_triangle(f, work) == d
            assert tail_suffix_triangle(f, work) == inverse_sweep(d)
            assert k[-1] == x[-1]
            checks['states'] += 1
            reference['contact_calls'] += 2
            reference['contact_gates'] += 2 * contact_gates(x)
            reference['old_inverse_triangle_gates'] += max(0, (n - 1) * (n - 2) // 2)
            reference['companion_inverse_gates'] += n - 1
            fixed += k == x
            digest.update(repr((x, k, d)).encode())
        assert fixed == table.count(n, 1 - n)
        rows.append(dict(width=n, contact_fixed_points=fixed))
    return dict(checks=dict(checks), rows=rows, constructor_work=dict(work),
                fast_retiming_work=dict(fast), reference_work=dict(reference),
                state_images_sha256=digest.hexdigest())


def exchange_inverse():
    checks, work, reference, digest = Counter(), Counter(), Counter(), sha256()
    for width in range(1, 8):
        for mass in range(1, 15):
            for raw in compositions(width, mass - 1):
                x = (raw[0] + 1,) + raw[1:]
                y = inverse_exchange(x, work)
                old, gates = undo_exchange(x)
                assert y == old
                assert exchange(y, reference) == x
                assert inverse_exchange(exchange(x, reference), work) == x
                checks['positive_head_words'] += 1
                reference['literal_inverse_gates'] += gates
                reference['literal_inverse_injections'] += y[0]
                digest.update(repr((x, y)).encode())
    return dict(checks=dict(checks), constructor_work=dict(work),
                reference_work=dict(reference), inverse_images_sha256=digest.hexdigest())


def charged_replay(x, duration, checks):
    checks['reference_sweeps'] += duration
    checks['reference_gates'] += duration * (len(x) - 1)
    return replay(x, duration)


def returns():
    checks, work, reference, corrections = Counter(), Counter(), Counter(), Counter()
    for n in range(1, 6):
        for mass in range(1, 11):
            for raw in compositions(n, mass - 1):
                y = (raw[0] + 1,) + raw[1:]
                result = double_one_return(y, work)
                x, visits, hits = charged_replay((1, 1) + y, result['elapsed'], checks)
                assert (x, visits) == (result['endpoint'], result['terminal_visits'])
                assert hits == [result['elapsed']]
                assert result['elapsed'] == sweep(y)[0] + 4
                reference['formula_check_gates'] += n - 1
                checks['arbitrary_mass_returns'] += 1
    for n in range(1, 10):
        for v in states(n):
            y = exchange(v, reference)
            vnext, duration = Family(3, 1).step(v, reference)
            result = double_one_return(y, work)
            phase, following = two_zero_phase(v, work), two_zero_phase(vnext, work)
            assert result['reduced'] == exchange(vnext, reference)
            assert inverse_exchange(result['reduced'], work) == vnext
            assert result['elapsed'] == duration + vnext[0] - v[0]
            endpoint, visits, _ = charged_replay(phase['source'], phase['elapsed'], checks)
            assert (endpoint, visits) == (phase['endpoint'], phase['terminal_visits'])
            endpoint, visits, _ = charged_replay(phase['source'], duration, checks)
            assert endpoint == following['source']
            correction = phase['terminal_visits'] - following['terminal_visits']
            assert visits == result['terminal_visits'] + correction
            corrections[correction] += 1
            checks['catalan_transports'] += 1
    examples = []
    for a, b, suffix in ((2, 0, 1), (2, 1, 0), (3, 0, 0)):
        source = (1, 1, a, 1, b, suffix)
        result = prefix_return(source)
        checks['reference_sweeps'] += result['elapsed']
        checks['reference_gates'] += 5 * result['elapsed']
        examples.append(dict(source=source, result=result,
                             empty_tail_elapsed=macro_summary(a, b)['elapsed']))
    return dict(checks=dict(checks), constructor_work=dict(work),
                reference_formula_work=dict(reference), count_corrections=dict(corrections),
                suffix_examples=examples)


def large_controls():
    work, reflection_work, table_work, reference = Counter(), Counter(), Counter(), Counter()
    big, rows = 2**1000, []
    for v in ((big,), (big, 0, 0, 7), (1, big, 0, 2), (big, big, big),
              (1,) * 30 + (big,)):
        inv = inverse_exchange(v, work)
        assert exchange(inv, reference) == v
        d = retiming_word_fast(v, reference)
        assert inv == d[:1] + retiming_word_fast(d[1:], reference)
        y = exchange(v, reference)
        result = double_one_return(y, work)
        phase = two_zero_phase(v, work)
        vnext, clock = Family(3, 1).step(v, reference)
        assert result['reduced'] == exchange(vnext, reference)
        assert result['elapsed'] == clock + vnext[0] - v[0]
        assert phase['endpoint'] == (1, 1) + y
        rows.append(dict(width=len(v), mass_bits=sum(v).bit_length(),
                         elapsed_bits=result['elapsed'].bit_length(),
                         terminal_visits=result['terminal_visits'],
                         inverse_sha256=sha256(repr(inv).encode()).hexdigest()))
    table, ranks = ReflectionTable(48, table_work), 0
    for n in range(1, 49):
        count = table.count(n, 1 - n)
        for rank in sorted({0, count // 2, count - 1}):
            x = table.unrank(n, 1 - n, rank)
            assert contact_reflection_diagonal(x, reflection_work) == x
            assert reflection(x) == x
            reference['contact_calls'] += 1
            reference['contact_gates'] += contact_gates(x)
            reference['old_inverse_triangle_gates'] += max(0, (n - 1) * (n - 2) // 2)
            assert table.rank(x, 1 - n) == rank
            ranks += 1
    return dict(binary_rows=rows, binary_constructor_work=dict(work),
                reflection_work=dict(reflection_work), fixed_rank_queries=ranks,
                table_work=dict(table_work), reference_work=dict(reference),
                scope='No binary-mass orbit is traversed; large controls check algebraic identities.')


def main():
    here = Path(__file__).resolve().parent
    result = dict(bridge=bridge(), inverse=exchange_inverse(), returns=returns(),
                  large=large_controls())
    sources = ('reflection_bridge.py', 'binary_exchange_inverse.py', 'double_one_return.py',
               'reflection_return_audit.py', 'test_reflection_bridge.py',
               'test_binary_exchange_inverse.py', 'test_double_one_return.py',
               'snaperz.py', 'arithmetic_return_family.py', 'binary_mass_retiming.py',
               'crossing_duality.py', 'cut_reflection.py', 'reflection_fixed_points.py',
               'four_cell_dynamics.py', 'quadratic_five_cell.py', 'return_program_search.py',
               'test_family_reversal.py')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest()
                               for name in sources}
    path = here / 'results' / 'reflection-return.json'
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(output=str(path), bridge=result['bridge']['checks'],
                          inverse=result['inverse']['checks'], returns=result['returns']['checks'],
                          large_fixed_ranks=result['large']['fixed_rank_queries'])))


if __name__ == '__main__':
    main()
