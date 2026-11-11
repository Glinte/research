"""Charged independent checks of the witness and periodic-block reductions."""

from collections import Counter
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

from erasure_block_transforms import (BLOCKS, PAIR_CLOCKS, TAIL_BLOCK, TAIL_PREFIX,
                                      TAIL_TIME, PairBoundary, certify_pair,
                                      certify_tail, verify_pair, verify_tail)
from scalar_counter import _advance
from terminal_three_barrier import sharp_witnesses
from terminal_three_erasure import (boundary_endpoint, diagonal_endpoint,
                                     erasure_endpoint, ordinary_visit_count,
                                     paired_endpoint)


def advance(current, work, erasing=False):
    if not current:
        return
    charge = 'erasure' if erasing else 'ordinary'
    work[charge + '_sweeps'] += 1
    work[charge + '_gates'] += len(current) - 1
    _advance(current)
    if erasing and current[-1]:
        assert current[-1] == 1
        current.pop()


def erase_power(source, time, work):
    current = list(source)
    for _ in range(time):
        advance(current, work, True)
    return tuple(current)


def clock(source, cap, work):
    current = list(source)
    elapsed = 0
    while current and elapsed < cap:
        advance(current, work, True)
        elapsed += 1
    return dict(status='complete' if not current else 'sweep_cap',
                elapsed=elapsed, endpoint=current)


def audit():
    construction, pair_work, pair_replay = Counter(), Counter(), Counter()
    pair_certificates = []
    for i, expected in enumerate(PAIR_CLOCKS):
        certificate = certify_pair(BLOCKS[i], work=pair_work)
        assert certificate.clock == expected and certificate.next_block == BLOCKS[i + 1]
        verify_pair(certificate, work=pair_replay)
        pair_certificates.append(asdict(certificate))

    failure_work = Counter()
    try:
        certify_pair(BLOCKS[-1], work=failure_work)
    except PairBoundary as error:
        assert error.elapsed == 9803 and error.single
        failure = dict(first_emission=error.elapsed, ordinary_pair=error.pair,
                       erasing_single=error.single, work=dict(failure_work))
    else:
        raise AssertionError('the fourth pair must fail its zero-boundary condition')

    tail_work, tail_replay = Counter(), Counter()
    tail_certificate = certify_tail(BLOCKS[-1], TAIL_TIME, work=tail_work)
    verify_tail(tail_certificate, work=tail_replay)
    assert tail_certificate.prefix == TAIL_PREFIX and tail_certificate.tail == TAIL_BLOCK
    tail_record = asdict(tail_certificate)
    tail_record['loop_configuration'] = ''.join(tail_certificate.loop_configuration)

    independent = Counter()
    for copies in range(18):
        assert erase_power(BLOCKS[0] * copies, sum(PAIR_CLOCKS), independent) == BLOCKS[3] * (copies // 8)
    for copies in range(1, 7):
        expected = () if copies == 1 else TAIL_PREFIX + TAIL_BLOCK * (copies - 2)
        assert erase_power(BLOCKS[3] * copies, TAIL_TIME, independent) == expected

    witnesses, boundary_checks, controls = [], [], []
    for n, source in enumerate(sharp_witnesses(200, construction), 1):
        ordinary, erasing, visits = list(source), list(source), 0
        for _ in range(n):
            advance(ordinary, independent)
            advance(erasing, independent, True)
            visits += ordinary[-1]
        assert tuple(ordinary) == diagonal_endpoint(n).materialize()
        assert tuple(erasing) == erasure_endpoint(n).materialize()
        assert visits == ordinary_visit_count(n)
        for stage, duration in enumerate(PAIR_CLOCKS, 1):
            for _ in range(duration):
                advance(erasing, independent, True)
            elapsed, endpoint = paired_endpoint(n, stage)
            assert elapsed == n + sum(PAIR_CLOCKS[:stage])
            assert tuple(erasing) == endpoint.materialize()
        if n in (47, 94, 95, 143, 191, 200):
            for _ in range(TAIL_TIME):
                advance(erasing, independent, True)
            elapsed, endpoint = boundary_endpoint(n)
            assert elapsed == n + 9988 and tuple(erasing) == endpoint.materialize()
            boundary_checks.append(dict(width=n, elapsed=elapsed, endpoint=tuple(erasing)))
        if n in (23, 46, 47, 71, 94):
            result = clock(source, 20000, independent)
            assert result['status'] == 'complete'
            expected = n + (81 if n < 47 else 9988)
            assert result['elapsed'] == expected
            controls.append(dict(width=n, **result))
        if n <= 14 or n in (47, 94, 95, 143, 200):
            witnesses.append(dict(width=n, diagonal=tuple(ordinary),
                                  erasure_endpoint=erasure_endpoint(n).materialize(),
                                  ordinary_terminal_visits=visits))

    single = clock(BLOCKS[-1], 10000, independent)
    assert single['status'] == 'complete' and single['elapsed'] == TAIL_TIME
    residual = clock(TAIL_PREFIX, 200000, independent)
    assert residual['status'] == 'sweep_cap' and len(residual['endpoint']) == 36

    here = Path(__file__).resolve().parent
    previous = json.loads((here / 'results/terminal-three-barrier.json').read_text())
    old_clocks = previous['witness_erasure_clocks_through_width_50']
    for n, value in enumerate(old_clocks, 1):
        offset = 0 if n == 1 else 1 if n <= 4 else 6 if n <= 10 else 22 if n <= 22 else 81 if n <= 46 else 9988
        assert value == n + offset

    large_width = 10**100 + 17
    elapsed, endpoint = boundary_endpoint(large_width)
    return dict(status='verified', witness_widths_checked=200,
                pair_certificates=pair_certificates, pair_construction_work=dict(pair_work),
                pair_replay_work=dict(pair_replay), fourth_pair_failure=failure,
                tail_certificate=tail_record, tail_construction_work=dict(tail_work),
                tail_replay_work=dict(tail_replay), independent_work=dict(independent),
                witness_construction_work=dict(construction), witnesses=witnesses,
                boundary_witness_checks=boundary_checks, literal_clock_controls=controls,
                last_pair_block_clock=single, hard_prefix_capped_erasure=residual,
                previous_clock_agreements=len(old_clocks),
                enormous_width_query=dict(width=large_width, elapsed=elapsed,
                                          endpoint=asdict(endpoint), endpoint_width=endpoint.width),
                limitations=['no general repeated doubling rule',
                             'erasure endpoints do not determine the original ordinary endpoint or period',
                             'fixed block certificates charge their full construction time',
                             'the 36-cell residual clock is not computed',
                             'no subexponential canonical pulse counter'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    sources = ('terminal_three_erasure.py', 'erasure_block_transforms.py',
               'terminal_three_erasure_audit.py', 'test_terminal_three_erasure.py',
               'test_erasure_block_transforms.py', 'terminal_three_barrier.py',
               'arithmetic_return_family.py', 'scalar_counter.py', 'snaperz.py',
               'binary_sweep_transducer.py', 'results/terminal-three-barrier.json')
    result['sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    destination = here / 'results/terminal-three-erasure.json'
    destination.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'witness_widths_checked',
                                                  'pair_construction_work', 'tail_construction_work',
                                                  'independent_work')}, indent=2))
