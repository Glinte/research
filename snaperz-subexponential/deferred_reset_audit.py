"""Cold forest batching controls, independent observations, and paid bounds."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from deferred_reset_coupling import DeferredResetPowers
from reset_coupling import ResetCoupledPowers, deficit_factors
from reset_coupling_audit import CAPS, check_kernel_tables, scalar
from scalar_counter import _advance
from snaperz import states
from test_reset_coupling import HARD_SOURCES


CONTROLLER_KEYS = ('kernel_sweeps', 'kernel_gates', 'kernel_memo_entries',
                   'coupled_blocks', 'pulls', 'zero_payload_pulls',
                   'unit_arrivals', 'quiet_clock', 'quiet_cycle_answers')


def checked_power(engine, source, horizon, work):
    before = engine.work.copy()
    result = engine.power(source, horizon)
    assert (result['state'], result['visits']) == scalar(source, horizon, work)
    assert result['clock'] == horizon and engine.active == 0
    delta = engine.work - before
    if len(source) >= 2 and horizon:
        cut = min(engine.prefix_width, len(source) - 1)
        parts = deficit_factors(source[cut:])
        mass, nonempty = sum(source[cut:]), sum(bool(part) for part in parts)
        arrivals = delta['unit_arrivals']
        payload = delta['total_pull_payload']
        bound = min(3 * arrivals + mass, nonempty + arrivals + payload)
        assert delta['deferred_power_queries'] <= bound
        assert delta['deferred_materialization_checks'] == (
            2 * arrivals + delta['pulls'] + delta['deferred_final_tree_references'])
        assert delta['deferred_tree_creations'] == (
            len(parts) + arrivals + payload + delta['pulls'] - delta['zero_payload_pulls'])
        assert delta['deferred_terminal_clock'] == horizon
        assert sum(result['state'][cut:]) == mass + arrivals - payload
    return result


def return_attempt(work):
    # Construct this phase independently from the saved hard source. No
    # discovered controller or return table is supplied to either solver.
    phase, _ = scalar(HARD_SOURCES[0], 53, work)
    left = phase[:17]
    assert phase[17:19] == (0, 0) and phase[19:23] == (3, 1, 0, 0)
    rows = []
    for word in states(4):
        current = list(left + (0, 0) + word + (0,))
        first_leak, returns = None, []
        for time in range(1, 209):
            _advance(current)
            work['sweeps'] += 1
            work['gates'] += len(current) - 1
            work['terminal_tests'] += 1
            work['return_coordinates'] += 20
            if current[-1] and first_leak is None:
                first_leak = time
            if tuple(current[:19]) == left + (0, 0) and current[-1] == 0:
                returns.append(dict(clock=time, word=current[19:23]))
        rows.append(dict(word=word, first_leak=first_leak,
                         returns=returns, endpoint=current))
    successes = [row for row in rows if row['returns'] and row['first_leak'] is None]
    assert len(successes) == 1 and successes[0]['word'] == (3, 1, 0, 0)
    assert successes[0]['returns'] == [dict(clock=208, word=[1, 3, 0, 0])]
    assert next(row for row in rows if row['word'] == (1, 3, 0, 0))['first_leak'] == 205
    return dict(left=left, horizon=208, four_cell_inputs=rows,
                conclusion='One guarded return; its output leaks on the next proposed lap.')


def audit():
    here = Path(__file__).resolve().parent
    previous = json.loads((here / 'results/reset-coupling.json').read_text())
    reference, diagnostic = Counter(), Counter()
    controls, longer, small = [], [], []
    for label, rows, target in (
            ('cold', previous['cold_residual_powers'], controls),
            ('longer', previous['longer_cold_powers'], longer)):
        for row in rows:
            source, horizon = tuple(row['source']), row['horizon']
            cut = len(source) // 2
            eager = ResetCoupledPowers(prefix_width=cut, **CAPS)
            old = eager.power(source, horizon)
            deferred = DeferredResetPowers(prefix_width=cut, **CAPS)
            result = checked_power(deferred, source, horizon, reference)
            assert result == old
            assert all(eager.work[key] == deferred.work[key] for key in CONTROLLER_KEYS)
            if not deferred.work['quiet_cycle_answers']:
                assert horizon <= len(deferred.kernels) * deferred.work['coupled_blocks']
            item = dict(source=source, horizon=horizon, prefix_width=cut,
                        result=result, eager_work=eager.statistics(),
                        deferred_work=deferred.statistics(),
                        kernel_table=check_kernel_tables(deferred),
                        controller_ledger_identical=True)
            if label == 'cold':
                item.update(job_width=row['job_width'], query_index=row['query_index'])
            target.append(item)
    for n in range(1, 9):
        engine = DeferredResetPowers(prefix_width=max(1, n // 2), **CAPS)
        checked = 0
        for source in states(n):
            for horizon in (0, 1, 7, 31):
                checked_power(engine, source, horizon, reference)
                checked += 1
        small.append(dict(width=n, queries=checked, work=engine.statistics(),
                          kernel_table=check_kernel_tables(engine)))
    attempted = return_attempt(diagnostic)
    names = set(previous['source_sha256'])
    names.update(('deferred_reset_coupling.py', 'test_deferred_reset_coupling.py',
                  'deferred_reset_audit.py'))
    return dict(result='Exact forest powers deferred across multiple coupled returns; controller iteration remains',
                caps_per_constructor_or_tail=CAPS,
                cold_residual_powers=controls, longer_cold_powers=longer,
                complete_small_powers=small, independent_reference_work=dict(reference),
                bounded_return_attempt=attempted, return_attempt_work=dict(diagnostic),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                               for name in sorted(names)},
                fixture_sha256={'results/reset-coupling.json':
                               sha256((here / 'results/reset-coupling.json').read_bytes()).hexdigest()},
                limitations=[
                    'No complete canonical counter integration or new width-69 run.',
                    'The exact same prefix kernels and coupled return blocks are processed.',
                    'H <= K R still applies without a quiet-cycle answer.',
                    'Fewer child queries do not bound the cost of constructing their answers.',
                    'Selected operations are not full bit complexity or resident-memory measurements.',
                    'The constructor and tail engine have separate caps; reported work adds both.',
                    'Earlier exploratory observer work is outside these fresh audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/deferred-reset-coupling.json').write_text(
        json.dumps(result, indent=2) + '\n')
    rows = result['cold_residual_powers']
    for measure in ('total_selected_operations', 'total_gates'):
        print(measure, sum(row['eager_work'][measure] for row in rows), '->',
              sum(row['deferred_work'][measure] for row in rows))
    print('Independent reference:', result['independent_reference_work'])
    print('Bounded return diagnostic:', result['return_attempt_work'])
