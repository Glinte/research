"""Reproduce the finite graph proof and independent height-two ring census."""

from collections import Counter
from hashlib import sha256
from itertools import accumulate, product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from bounded_four_wave import wave_period, wave_state
from bounded_three import shield_block
from height_two_certificate import build_certificate
from height_two_rings import recognize
from ring_parking import parking


def reference(x, counts):
    n = len(x)
    counts['reference_inverse_sweeps'] += 1
    counts['reference_inverse_gates'] += 3*n - 1
    return inverse_sweep(x * 3)[n:2*n]


def main():
    certificate = build_certificate()
    counts, construction, digest = Counter(), Counter(), sha256()
    widths, sharp = [], {}
    for n in range(1, 13):
        row = Counter(width=n)
        for h in product(range(3), repeat=n):
            counts['height_candidates'] += 1
            if min(h) != 0 or any(h[i - 1] - h[i] > 1 for i in range(n)):
                continue
            x = tuple(1 + a - h[i - 1] for i, a in enumerate(h))
            counts['normalized_height_words'] += 1
            row['inputs'] += 1
            # No theorem-derived sweep cap is imposed on this reference.
            seen, history, y = {}, [], x
            while y not in seen and max(parking(y)['odometer']) <= 2:
                seen[y] = len(history)
                history.append(y)
                y = reference(y, counts)
            answer = recognize(x, construction)
            if y not in seen:
                assert answer is None
                row['rejected'] += 1
                digest.update(repr((h, None)).encode())
                continue
            split = seen[y]
            assert answer is not None
            assert answer.prefix == tuple(history[:split])
            assert answer.cycle == tuple(history[split:])
            assert answer.period in (1, 3, 10)
            row[f'period_{answer.period}'] += 1
            row['maximum_preperiod'] = max(row['maximum_preperiod'], answer.preperiod)
            sharp.setdefault(str(answer.period), dict(occupancy=x,
                                                      preperiod=answer.preperiod))
            digest.update(repr((h, answer.preperiod, answer.period)).encode())
        widths.append(dict(row))

    # The unbounded-period family belongs to the next height level.
    for n in range(5, 101):
        peak = 0
        for t in range(wave_period(n)):
            x = wave_state(n, t)
            peak = max(peak, max(accumulate(a - 1 for a in x)))
            assert reference(x, counts) == wave_state(n, t - 1)
            counts['height_three_wave_phases'] += 1
        assert peak == 3

    # Large spatial controls use different shield widths and phases, so this
    # is not merely a short spatial word repeated many times.
    large = shield_block(100003, 2) + shield_block(19, 1) + shield_block(43, 0)
    work = Counter()
    result = recognize(large, work)
    assert result.preperiod == 0 and result.period == 3
    y = large
    for _ in range(3):
        y = reference(y, counts)
    assert y == large
    time = 10**1000 + 7
    endpoint = result.state_at(time)
    assert endpoint == result.cycle[time % 3]
    queries = []
    for site in (0, 100001, 100003, len(large)-1):
        visits = result.one_visits(site, time)
        laps, rem = divmod(time, 3)
        assert visits == laps*sum(a[site] == 1 for a in result.cycle) + sum(
            a[site] == 1 for a in result.cycle[:rem])
        queries.append(dict(site=site, visits_bits=visits.bit_length()))

    root = Path(__file__).parent
    sources = ('height_two_certificate.py', 'height_two_rings.py', 'height_two_audit.py',
               'test_height_two_rings.py', 'ring_dynamics.py', 'ring_parking.py',
               'arithmetic_return_family.py', 'bulk_stationary.py',
               'bounded_four_wave.py', 'bounded_three.py', 'snaperz.py')
    report = dict(scope='critical rings of height at most two; no canonical counter',
                  graph_certificate=certificate, counts=dict(counts), widths=widths,
                  construction_work=dict(construction), period_controls=sharp,
                  large_control=dict(width=len(large), time_bits=time.bit_length(),
                                     preperiod=result.preperiod, period=result.period,
                                     work=dict(work), queries=queries,
                                     endpoint_sha256=sha256(repr(endpoint).encode()).hexdigest()),
                  reference_sha256=digest.hexdigest(),
                  source_sha256={name: sha256((root/name).read_bytes()).hexdigest()
                                 for name in sources})
    destination = root/'results/height-two-rings.json'
    destination.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(counts=report['counts'], construction_work=dict(construction),
                          large_width=len(large), large_time_bits=time.bit_length(),
                          source_hashes=len(sources), result=str(destination))))


if __name__ == '__main__':
    main()
