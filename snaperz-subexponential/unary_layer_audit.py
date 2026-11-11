"""Independent interval checks, charged compiler comparisons, and a hard cap."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from binary_sweep_transducer import encode_catalan
from erasure_block_transforms import BLOCKS
from scalar_counter import _advance
from snaperz import states
from unary_dyadic import trace
from unary_layer_compiler import CompilerLimit, LayerCompiler


def scalar(source, time, work):
    ordinary, erasing, visits = list(source), list(source), 0
    for _ in range(time):
        if ordinary:
            work['ordinary_sweeps'] += 1
            work['ordinary_gates'] += len(ordinary) - 1
            _advance(ordinary)
            visits += ordinary[-1]
        if erasing:
            work['erasure_sweeps'] += 1
            work['erasure_gates'] += len(erasing) - 1
            _advance(erasing)
            if erasing[-1]:
                erasing.pop()
    return tuple(ordinary), tuple(erasing), visits


def raw_reference(record, copies):
    mu, period = record.preperiod, record.period
    if copies < mu:
        return ''.join(record.emissions[:copies])
    loops, remainder = divmod(copies - mu, period)
    return (''.join(record.emissions[:mu]) + ''.join(record.emissions[mu:]) * loops
            + ''.join(record.emissions[mu:mu + remainder]))


def counter_difference(after, before):
    return {name: value - before.get(name, 0) for name, value in after.items()
            if value != before.get(name, 0)}


def supplied_canonical_controls(work):
    records = []
    for n in range(1, 25):
        root = [n] + [0] * (n - 1)
        current, visits = root.copy(), 0
        for period in range(1, 50001):
            work['canonical_reference_sweeps'] += 1
            work['canonical_reference_gates'] += n - 1
            _advance(current)
            visits += current[-1]
            if current == root:
                break
        else:
            raise RuntimeError('canonical control cap')
        compiler = LayerCompiler('10', period)
        cold = compiler.statistics()
        interval = compiler.ordinary(n)
        assert interval.endpoint.materialize() == (1,) * n
        assert interval.terminal_visits == visits and interval.clock == period
        records.append(dict(width=n, supplied_period=period, terminal_visits=visits,
                            epsilon=visits % 2 if n >= 2 else 0,
                            cold_compiler=cold, final_compiler=compiler.statistics()))
    return records


def audit():
    independent, small_work, small_cases = Counter(), Counter(), 0
    for n in range(1, 7):
        for block in states(n):
            for depth in (0, 1, 2, 3, 5, 9, 16, 31):
                compiler = LayerCompiler(encode_catalan(block), depth)
                for copies in range(6):
                    ordinary, erasure, visits = scalar(block * copies, depth, independent)
                    interval = compiler.ordinary(copies)
                    assert interval.endpoint.materialize() == ordinary
                    assert interval.terminal_visits == visits
                    assert compiler.erasure(copies).materialize() == erasure
                    small_cases += 1
                stats = compiler.statistics()
                small_work.update(stats['work'])
                assert stats['response_entries'] <= 4 * stats['nodes']

    comparisons = []
    bulk_probe = None
    for label, block, depth in (('ones_23', (1,), 23), ('ones_475', (1,), 475),
                                ('ones_9907', (1,), 9907), ('triple_81', BLOCKS[0], 81),
                                ('block24_9907', BLOCKS[-1], 9907)):
        word = encode_catalan(block)
        compiler = LayerCompiler(word, depth)
        cold = compiler.statistics()
        # The old compiler walks all input-copy configurations. Its discovery
        # cap is the proved, possibly nonminimal aligned loop boundary.
        reference_work = Counter()
        reference = trace(word, ('N',) * depth, cold['preperiod'] + cold['period'], reference_work)
        assert reference.period == cold['period'] and reference.preperiod <= cold['preperiod']

        huge = 10**100 + 17
        interval, erasure = compiler.ordinary(huge), compiler.erasure(huge)
        # These copy counts have exactly the same entire cascade configuration.
        control = cold['preperiod'] + 16 * cold['period'] + (huge - cold['preperiod']) % cold['period']
        ordinary_control, erasure_control, visits = scalar(block * control, depth, independent)
        assert interval.terminal_visits == visits
        assert interval.endpoint.width == huge * len(block)
        assert erasure.width == huge * len(block) - (control * len(block) - len(erasure_control))
        for endpoint, literal in ((interval.endpoint, ordinary_control), (erasure, erasure_control)):
            for index in range(8):
                assert endpoint.at(index) == literal[index]
                assert endpoint.at(endpoint.width - 1 - index) == literal[-1 - index]
        huge_stats = compiler.statistics()
        huge_record = dict(copies=huge, same_phase_control=control,
                           ordinary_width=interval.endpoint.width, erasure_width=erasure.width,
                           clock=interval.clock, terminal_visits=interval.terminal_visits,
                           terminal_parity=interval.terminal_parity,
                           added_nodes=huge_stats['nodes'] - cold['nodes'],
                           selected_query_work=huge_stats['selected_work'] - cold['selected_work'],
                           query_work=counter_difference(huge_stats['work'], cold['work']))

        queries = sorted({0, 1, 2, 3, 7, 16, 31, 32, 63, 64,
                          reference.preperiod, cold['preperiod'], cold['preperiod'] + 1,
                          cold['preperiod'] + cold['period'] - 1,
                          cold['preperiod'] + 2 * cold['period'] + 1})
        for copies in queries:
            expected = raw_reference(reference, copies)
            actual = ''.join(map(str, compiler.grammar.materialize(compiler.raw(copies))))
            assert actual == expected
            if copies * len(block) <= 256:
                ordinary, erased, visits = scalar(block * copies, depth, independent)
                result = compiler.ordinary(copies)
                assert result.endpoint.materialize() == ordinary and result.terminal_visits == visits
                assert compiler.erasure(copies).materialize() == erased
        comparisons.append(dict(label=label, block=block, cold_compiler=cold,
                                reference_preperiod=reference.preperiod, reference_period=reference.period,
                                reference_work=dict(reference_work), enormous_query=huge_record,
                                literal_query_copy_counts=queries))
        if label == 'ones_9907':
            before, seen, duplicates = compiler.work.total, {}, []
            symbols = 0
            for layer, record in enumerate(compiler.layers[1:], 1):
                bits = compiler.grammar.materialize(record.loop, 256)
                symbols += len(bits)
                key = record.period, record.loop_state, bits
                if key in seen:
                    duplicates.append((seen[key], layer))
                else:
                    seen[key] = layer
            assert not duplicates
            bulk_probe = dict(depth=depth, distinct_keys=len(seen), duplicates=duplicates,
                              stored_key_symbols=symbols,
                              selected_probe_work=compiler.work.total - before)

    canonical = supplied_canonical_controls(independent)
    here = Path(__file__).resolve().parent
    saved = json.loads((here / 'results/erasure-marginal-clock.json').read_text())

    def saved_period(value):
        if isinstance(value, dict):
            if value.get('width') == 50 and value.get('period') == 439822:
                return True
            return any(saved_period(child) for child in value.values())
        if isinstance(value, list):
            return any(saved_period(child) for child in value)
        return False

    assert saved_period(saved)
    try:
        LayerCompiler('10', 439822, max_nodes=50000, max_work=1000000)
    except CompilerLimit as error:
        capped = dict(status='resource_cap', reason=str(error), **error.statistics)
        assert capped['depth'] < capped['requested_depth'] == 439822
    else:
        raise AssertionError('the bounded hard control unexpectedly completed; re-evaluate the audit')

    return dict(status='verified', complete_small_physical_queries=small_cases,
                small_query_work=dict(small_work), independent_work=dict(independent),
                cold_comparisons=comparisons, supplied_canonical_period_controls=canonical,
                width50_supplied_period_cap=capped, bulk_loop_probe=bulk_probe,
                supplied_time_source='results/erasure-marginal-clock.json',
                limitations=['fixed-time compilation still constructs one layer per supplied sweep',
                             'grammar growth has no polynomial guarantee',
                             'operation types differ between the two compilers; counts are not a runtime theorem',
                             'canonical periods in controls were supplied by charged scalar reference traversal',
                             'the width-50 supplied-period compilation did not finish',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    files = ('unary_layer_compiler.py', 'unary_layer_audit.py', 'test_unary_layer_compiler.py',
             'annotated_circuit_obstruction.py', 'unary_dyadic.py', 'binary_sweep_transducer.py',
             'erasure_block_transforms.py', 'scalar_counter.py', 'snaperz.py')
    files += ('results/erasure-marginal-clock.json',)
    result['sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in files}
    (here / 'results/unary-layer-compiler.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(dict(status=result['status'], physical_queries=result['complete_small_physical_queries'],
                         independent_work=result['independent_work'],
                         comparisons=[dict(label=r['label'], cold_work=r['cold_compiler']['selected_work'],
                                           nodes=r['cold_compiler']['nodes'], reference=r['reference_work'])
                                      for r in result['cold_comparisons']],
                         capped=result['width50_supplied_period_cap']), indent=2))
