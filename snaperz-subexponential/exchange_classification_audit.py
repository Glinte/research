"""Charged finite and binary-mass checks of the exchange classifications."""

from collections import Counter
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from arithmetic_return_family import exchange
from binary_exchange_inverse import inverse_exchange
from exchange_chamber import advance as chamber_advance, encode, offsets
from exchange_chamber import period_census as chamber_census, primitive_period
from four_cell_exchange import ExchangeOrbit, advance, orbit_shift, period_census
from test_family_reversal import compositions


def full_shells():
    checks, work, reference, rows, digest = Counter(), Counter(), Counter(), [], sha256()
    for n in range(1, 5):
        for mass in range(1, 41):
            unseen = {(x[0] + 1,) + x[1:] for x in compositions(n, mass - 1)}
            census = Counter()
            while unseen:
                start = x = min(unseen)
                orbit, actual = ExchangeOrbit(start, work), []
                while not actual or x != start:
                    actual.append(x)
                    unseen.remove(x)
                    x = exchange(x, reference)
                    checks['reference_exchanges'] += 1
                assert len(actual) == orbit.period
                census[len(actual)] += 1
                heads = visits = 0
                for time, x in enumerate(actual):
                    local = Counter()
                    located = ExchangeOrbit(x, local)
                    checks['max_constructor_exchanges'] = max(checks['max_constructor_exchanges'], local['exchange_calls'])
                    checks['max_constructor_gates'] = max(checks['max_constructor_gates'], local['local_gates'])
                    work.update(local)
                    assert (located.key, located.phase) == (orbit.key, (orbit.phase + time) % orbit.period)
                    assert orbit.state_at(orbit.phase + time) == x
                    summary = orbit.interval(orbit.phase, time)
                    assert (summary['exchange_clock'], summary['terminal_visits']) == (heads, visits)
                    clock = located.clock_before(located.phase)
                    for offset in sorted({0, x[0] - 1}):
                        assert located.locate_clock(clock + offset) == (located.phase, offset)
                        checks['clock_inverse_queries'] += 1
                    heads += x[0]
                    visits += x[-1] == 1
                    digest.update(repr((x, located.key, located.phase)).encode())
                    checks['states'] += 1
                assert (heads, visits) == (orbit.clock_period, len(orbit.events))
            assert dict(census) == period_census(n, mass)
            assert sum(p * k for p, k in census.items()) == comb(mass + n - 2, n - 1)
            checks['cycles'] += sum(census.values())
            rows.append(dict(width=n, mass=mass, census=dict(census)))
    return dict(checks=dict(checks), constructor_work=dict(work), reference_work=dict(reference),
                rows=rows, addresses_sha256=digest.hexdigest())


def chambers():
    checks, reference, digest, rows = Counter(), Counter(), sha256(), []
    for n in range(2, 11):
        for surplus in range(9):
            periods = Counter()
            for u in compositions(n, surplus):
                x = encode(u)
                assert exchange(x, reference) == encode(u[1:] + u[:1])
                periods[primitive_period(u)] += 1
                checks['states'] += 1
                checks['reference_exchanges'] += 1
                digest.update(repr((x, u)).encode())
                if n <= 5:
                    y, heads, visits = x, 0, 0
                    for _ in range(2 * n + 1):
                        heads += y[0]
                        visits += y[-1] == 1
                        y = exchange(y, reference)
                        checks['reference_exchanges'] += 1
                    got = chamber_advance(x, 2 * n + 1)
                    assert (got['endpoint'], got['exchange_clock'], got['terminal_visits']) == (y, heads, visits)
                    checks['interval_checks'] += 1
            mass = sum(offsets(n)) + surplus
            census = chamber_census(n, mass)
            assert census == {d: k // d for d, k in periods.items()}
            assert sum(d * k for d, k in census.items()) == comb(surplus + n - 1, n - 1)
            rows.append(dict(width=n, surplus=surplus, census=census))
    return dict(checks=dict(checks), reference_work=dict(reference), rows=rows,
                source_words_sha256=digest.hexdigest())


def large_controls():
    big, duration = 2**1000, 2**5000 + 1234567
    work, reference, rows = Counter(), Counter(), []
    sources = ((1, 2, 1, big), (big, 0, 1, 1), (1, 0, big, 2),
               (2, big, big + 1, big + 2), (big, big, big, big),
               (big, 1, 0, 2), (big,), (big, 2), (big, 1, big))
    for x in sources:
        orbit = ExchangeOrbit(x, work)
        result = advance(x, duration, work)
        assert exchange(result['endpoint'], reference) == orbit.state_at(orbit.phase + duration + 1)
        assert inverse_exchange(result['endpoint'], reference) == orbit.state_at(orbit.phase + duration - 1)
        assert orbit_shift(x, result['endpoint'], work) == duration % orbit.period
        step, offset = orbit.locate_clock(duration)
        assert orbit.clock_before(step) + offset == duration
        assert 0 <= offset < orbit.state_at(step)[0]
        y, heads, visits = x, 0, 0
        for _ in range(1000):
            heads += y[0]
            visits += y[-1] == 1
            y = exchange(y, reference)
        checked = advance(x, 1000, work)
        assert (checked['endpoint'], checked['exchange_clock'], checked['terminal_visits']) == (y, heads, visits)
        rows.append(dict(width=len(x), mass_bits=sum(x).bit_length(), mode=orbit.mode,
                         period_bits=orbit.period.bit_length(), clock_period_bits=orbit.clock_period.bit_length(),
                         input_time_bits=duration.bit_length(),
                         endpoint_sha256=sha256(repr(result['endpoint']).encode()).hexdigest()))
    chamber_rows = []
    for n in (4, 17, 69, 100):
        u = tuple((big + i if i % 3 else 1) for i in range(n))
        x, result = encode(u), chamber_advance(encode(u), duration)
        assert exchange(result['endpoint'], reference) == chamber_advance(x, duration + 1)['endpoint']
        period = result['period']
        assert chamber_advance(x, period)['exchange_clock'] == period * (sum(x) + 2 * n - 3) // n
        census = chamber_census(n, sum(x))
        assert sum(d * k for d, k in census.items()) == comb(sum(u) + n - 1, n - 1)
        chamber_rows.append(dict(width=n, mass_bits=sum(x).bit_length(), period=period,
                                 clock_bits=result['exchange_clock'].bit_length()))
    return dict(rows=rows, chamber_rows=chamber_rows, constructor_work=dict(work),
                reference_work=dict(reference), reference_replay_exchanges=1000 * len(sources),
                scope='Binary times are not traversed. Exchange clocks and E-boundary observations only.')


def main():
    here = Path(__file__).resolve().parent
    result = dict(shells=full_shells(), chambers=chambers(), large=large_controls())
    sources = ('four_cell_exchange.py', 'exchange_chamber.py', 'exchange_classification_audit.py',
               'test_four_cell_exchange.py', 'test_exchange_chamber.py',
               'arithmetic_return_family.py', 'binary_exchange_inverse.py',
               'snaperz.py', 'test_family_reversal.py')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    path = here / 'results' / 'exchange-classification.json'
    path.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(output=str(path), shells=result['shells']['checks'],
                          chambers=result['chambers']['checks'], large_constructor_gates=result['large']['constructor_work']['local_gates'])))


if __name__ == '__main__':
    main()
