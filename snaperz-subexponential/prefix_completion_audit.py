"""Charge proper-prefix code construction and suffix assembly separately."""

from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

from prefix_completion_jumps import count_prefix_jumps, run_from_prime
from prime_completion_counter import balanced_prefixes
from scalar_counter import _advance
from snaperz import states


def scalar(source, stop_at_prime=False, cap=2_000_000):
    current = list(source)
    visits = 0
    for elapsed in range(1, cap + 1):
        _advance(current)
        visits += current[-1]
        hit = (len(balanced_prefixes(current)) == 1 if stop_at_prime
               else tuple(current) == tuple(source))
        if hit:
            return {'state': tuple(current), 'clock': elapsed, 'terminal_visits': visits,
                    'work': {'sweeps': elapsed, 'gates': elapsed * (len(source) - 1)}}
    raise AssertionError('independent scalar reference cap exhausted')


def audit():
    here = Path(__file__).resolve().parent
    small = []
    for width in range(1, 10):
        count = source_sweeps = source_gates = reference_sweeps = 0
        for state in states(width):
            if len(balanced_prefixes(state)) != 1:
                continue
            result = run_from_prime(state, 20000, first_prime=True)
            reference = scalar(state, stop_at_prime=True, cap=10000)
            assert result['status'] == 'complete'
            for key in ('state', 'clock', 'terminal_visits'):
                assert result[key] == reference[key]
            count += 1
            w = result['work']
            source_sweeps += sum(w[k] for k in
                                 ('scalar_sweeps', 'code_sweeps', 'power_sweeps', 'arrival_sweeps'))
            source_gates += sum(w[k] for k in
                                ('scalar_gates', 'code_gates', 'power_gates', 'arrival_gates'))
            reference_sweeps += reference['clock']
        small.append({'width': width, 'prime_returns': count,
                      'source_sweeps': source_sweeps, 'source_gates': source_gates,
                      'reference_sweeps': reference_sweeps,
                      'reference_gates': reference_sweeps * (width - 1)})

    fixture = here / 'results/erasure-completion-counter.json'
    saved = {row['width']: row for row in json.loads(fixture.read_text())['canonical_controls']}
    controls, default = [], {}
    for width in [*range(1, 41), 50, 69]:
        start = perf_counter()
        result = count_prefix_jumps(width)
        result['diagnostic_seconds'] = perf_counter() - start
        assert result['status'] == 'complete'
        for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
            assert result[key] == saved[width][key]
        start = perf_counter()
        reference = scalar(result['source'])
        reference['diagnostic_seconds'] = perf_counter() - start
        assert (result['period'], result['terminal_visits']) == (
            reference['clock'], reference['terminal_visits'])
        result['scalar_reference'] = reference
        default[width] = result
        controls.append(result)

    ablations = []
    for width in (25, 35, 50, 69):
        for cut in ('largest', 'balanced'):
            for cache in ('none', 'queries', 'checkpoints'):
                reused = cut == 'largest' and cache == 'checkpoints'
                if reused:
                    result = default[width]
                else:
                    start = perf_counter()
                    result = count_prefix_jumps(width, cache_mode=cache, cut_rule=cut)
                    result['diagnostic_seconds'] = perf_counter() - start
                assert result['status'] == 'complete'
                for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
                    assert result[key] == default[width][key]
                if cache == 'none':
                    assert result['work']['code_reused_clock'] == 0
                    assert (result['work']['scalar_sweeps'] + result['work']['code_sweeps']
                            == result['period'])
                ablations.append({'width': width, 'cut_rule': cut, 'cache_mode': cache,
                                  'reuses_default_run': reused,
                                  'period': result['period'], 'terminal_visits': result['terminal_visits'],
                                  'work': result['work'],
                                  'diagnostic_seconds': result['diagnostic_seconds']})

    executed = [row['work'] for row in controls] + [
        row['work'] for row in ablations if not row['reuses_default_run']]
    files = ['prefix_completion_jumps.py', 'prefix_completion_audit.py',
             'test_prefix_completion_jumps.py', 'completion_from_code.py',
             'prime_completion_counter.py', 'erasure_marginal_clock.py',
             'sixteen_section.py', 'snaperz.py', 'scalar_counter.py']
    return {'result': 'Proper-prefix completion jumps preserve first-prime returns and canonical counts',
            'small_prime_returns': small, 'canonical_controls': controls,
            'ablations': ablations,
            'complete_counter_work': {key: (max if key.startswith('peak_') else sum)(
                                          row[key] for row in executed)
                                      for key in executed[0]},
            'independent_reference_work': {
                key: sum(row['scalar_reference']['work'][key] for row in controls)
                for key in ('sweeps', 'gates')},
            'fixture': str(fixture.relative_to(here)),
            'fixture_sha256': sha256(fixture.read_bytes()).hexdigest(),
            'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in files},
            'limitations': [
                'without code reuse, code construction plus scalar steps already equals the full period',
                'suffix reconstruction is additional work and can consume the construction saving',
                'neither the number of prefix jumps nor the cache size has a subexponential bound',
                'wall times are single-run implementation diagnostics, not asymptotic or stable speed claims',
                'ledgers count sweeps, gates, stored coordinates, and selected bookkeeping, not total bit operations',
                'the default rows reused in the ablation table are charged only once',
                'aggregate peak fields take the maximum across runs; other fields sum executed runs',
                'no subexponential counter or general complexity lower bound is established']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
