"""Complete local proof certificate and independent unary-cascade controls."""

from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from binary_sweep_transducer import encode_catalan, feed
from scalar_counter import _advance
from snaperz import states
from unary_dyadic import STATES, bounds, monoid, trace, verify_monoid


def audit():
    records, local_work = monoid(), Counter()
    verify_monoid(records, local_work)
    traces, count, maxima = Counter(), 0, {}

    def check(word, configuration):
        nonlocal count
        t = len(configuration)
        result = trace(word, configuration, min(4096, bounds(t)['configurations']), traces)
        assert result.preperiod <= bounds(t, result.period)['preperiod']
        assert result.preperiod + result.period <= bounds(t)['configurations']
        count += 1
        row = maxima.setdefault(t, dict(depth=t, max_period=0, max_preperiod=0))
        row['max_period'] = max(row['max_period'], result.period)
        row['max_preperiod'] = max(row['max_preperiod'], result.preperiod)
        return result

    for length in range(7):
        for bits in product('01', repeat=length):
            word = ''.join(bits)
            for depth in range(25):
                check(word, ('N',) * depth)
    zero_start_count = count
    for depth in range(6):
        for configuration in product(STATES, repeat=depth):
            for word in ('', '0', '1', '01', '10', '0011', '101100'):
                check(word, configuration)
    arbitrary_start_count = count - zero_start_count

    physical, physical_cases = Counter(), 0

    def remaining(source, time):
        current = list(source)
        for _ in range(time):
            if not current:
                break
            physical['sweeps'] += 1
            physical['gates'] += len(current) - 1
            _advance(current)
            if current[-1]:
                current.pop()
        return len(current)

    for width in range(1, 6):
        for block in states(width):
            for depth in range(13):
                result = check(encode_catalan(block), ('N',) * depth)
                mu, period = result.preperiod, result.period
                loop = ''.join(result.emissions[mu:mu + period])
                assert loop.count('0') == width * period
                for residue in range(period):
                    copies = mu + residue
                    delta = copies * width - remaining(block * copies, depth)
                    following = (copies + period) * width - remaining(block * (copies + period), depth)
                    assert delta == following and 0 <= delta <= depth
                    physical_cases += 1

    previous = []
    for depth in (0, 1, 2, 6, 16, 23, 475):
        result = check('10', ('N',) * depth)
        previous.append(dict(depth=depth, preperiod=result.preperiod, period=result.period,
                             conditional_bound=bounds(depth, result.period)))
    words = ('10101100', '11001010')
    signatures = [tuple(feed(s, word)[0] for s in STATES) for word in words]
    assert signatures[0] == signatures[1] == ('R', 'R', 'R', 'N')
    collision = []
    for word in words:
        result = check(word, ('N', 'N'))
        collision.append(dict(word=word, preperiod=result.preperiod, period=result.period))
    assert [(r['preperiod'], r['period']) for r in collision] == [(0, 2), (2, 2)]
    return dict(status='verified', monoid=records, monoid_construction_entries=63 * 2 * 4,
                monoid_replay_work=dict(local_work), zero_start_traces=zero_start_count,
                arbitrary_start_traces=arbitrary_start_count, total_traces=count,
                trace_work=dict(traces), observed_maxima=list(maxima.values()),
                physical_deletion_period_checks=physical_cases, physical_work=dict(physical),
                all_one_controls=previous, one_layer_summary_collision=collision,
                limitations=['spatial input-copy periods only; no restriction on ordinary temporal periods',
                             'the loop-discovery bound remains exponential in supplied time',
                             'fixed-time deletion periodicity is not a dyadic first-erasure-time law',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    files = ('unary_dyadic.py', 'unary_dyadic_audit.py', 'test_unary_dyadic.py',
             'binary_sweep_transducer.py', 'scalar_counter.py', 'snaperz.py')
    result['sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in files}
    (here / 'results/unary-dyadic-periods.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'total_traces', 'trace_work',
                                                  'physical_deletion_period_checks', 'physical_work')}, indent=2))
