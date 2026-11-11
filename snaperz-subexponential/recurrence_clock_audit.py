"""Audit conditional recurrence readout, separating construction from labels.

Saved hard clocks are deliberately preencoded controls. The only clocks
constructed from Snaperz inputs use the previously proved short root cone.
Every new physical step is an independent root-cone verification step.
"""

import hashlib
import json
from pathlib import Path

from recurrence_clocks import multiply, step_clock_candidates, supplied_clock_recurrence
from snaperz import sweep


def checked_prior(here, name):
    raw = (here / name).read_bytes()
    prior = json.loads(raw)
    for source, expected in prior['source_sha256'].items():
        if hashlib.sha256((here / source).read_bytes()).hexdigest() != expected:
            raise ValueError(f'prior source changed: {source}')
    return prior, dict(path=name, sha256=hashlib.sha256(raw).hexdigest(),
                       verified_source_files=len(prior['source_sha256']))


def root_cone_control(width):
    # Construct from width, before the independent physical verification.
    coefficients = ((2 - width, 1), (width - 2, -1))
    extracted = step_clock_candidates(coefficients, 4**width)
    assert extracted['candidate_clocks'] == [width - 1]
    expected_endpoint = (1,) * width
    state, ticks, gates = (width,) + (0,) * (width - 1), 0, 0
    while not state[-1]:
        if ticks >= width:
            raise AssertionError('root-cone first-event formula failed')
        state = sweep(state)
        ticks += 1
        gates += width - 1
    assert ticks == extracted['candidate_clocks'][0] and state == expected_endpoint
    return dict(width=width, constructor='known root-cone identity; coefficients derived from width',
                coefficients=coefficients, extraction=extracted,
                endpoint_before_erasure=expected_endpoint,
                endpoint_after_erasure=expected_endpoint[:-1], terminal_visit_parity=1,
                construction_snaperz_sweeps=0,
                independent_verification=dict(sweeps=ticks, local_gates=gates))


def main():
    here = Path(__file__).resolve().parent
    stopped_name = 'results/stopped-root-basin.json'
    periods_name = 'results/rational-readout-obstruction.json'
    stopped, stopped_source = checked_prior(here, stopped_name)
    periods, period_source = checked_prior(here, periods_name)
    earlier = dict(discovery_sweeps=0, discovery_gates=0, stopped_sweeps=0,
                   stopped_gates=0, erasure_sweeps=0, erasure_gates=0)
    preencoded = []
    for group in ('canonical_section_controls', 'canonical_ones_controls'):
        for index, row in enumerate(stopped[group]):
            comparison = row['comparison']
            state, run, erasure = comparison['start'], comparison['stopped'], comparison['erasure']
            assert state == comparison['prefix'] + [1]
            assert run['status'] == 'root' and erasure['status'] == 'complete'
            assert run['events'] == erasure['departures']
            delay = run['first_event']
            assert delay == run['events'][0]
            coefficients = supplied_clock_recurrence(delay)
            extracted = step_clock_candidates(coefficients, 4**len(comparison['prefix']))
            assert extracted['candidate_clocks'] == [delay]
            if 'discovery' in row:
                discovery = row['discovery']
                assert discovery['source'] == state and discovery['longest_run'] == delay
                earlier['discovery_sweeps'] += discovery['sweeps']
                earlier['discovery_gates'] += discovery['gates']
            earlier['stopped_sweeps'] += run['sweeps']
            earlier['stopped_gates'] += run['gates']
            earlier['erasure_sweeps'] += erasure['work']['sweep_ticks']
            earlier['erasure_gates'] += erasure['work']['local_gates']
            preencoded.append(dict(prior_group=group, prior_index=index, width=len(state),
                                   already_known_delay=delay, coefficients=coefficients,
                                   extraction=extracted, new_snaperz_sweeps=0,
                                   clock_constructor=False))

    root_cones = [root_cone_control(width) for width in range(2, 21)]
    large_delay = 10**60 + 12345
    large = step_clock_candidates(supplied_clock_recurrence(large_delay), 10**100)
    assert large['candidate_clocks'] == [large_delay]
    assert large['work']['all_one_polynomial_checks'] == 0
    assert large['work']['transition_equation_checks'] == 1

    polynomial = multiply((-3, 1), (-10, 1))
    ambiguous = step_clock_candidates((polynomial, tuple(-a for a in polynomial)), 100)
    inconsistent = step_clock_candidates(((-7, 1), (1,)), 100)
    assert ambiguous['candidate_clocks'] == [4, 11]
    assert inconsistent['status'] == 'inconsistent'

    orders = []
    for row in periods['canonical_controls']:
        counter = row['direct_counter']
        assert counter['status'] == 'verified'
        period = counter['period']
        orders.append(dict(width=row['width'], already_known_period=period,
                           homogeneous_recurrence_order_floor=period,
                           polynomial_forcing_order_floor=period - 1,
                           new_snaperz_sweeps=0))

    sources = ('recurrence_clocks.py', 'recurrence_clock_audit.py',
               'test_recurrence_clocks.py', 'recurrence-clock-certificates.md',
               'snaperz.py', stopped_name, periods_name)
    result = dict(
        scope='Conditional exact readout only. No new hard clock or fast recurrence constructor.',
        prior_sources=[stopped_source, period_source],
        earlier_selected_stopped_control_work=earlier,
        earlier_period_control_work=dict(sweeps=periods['total_direct_sweeps'],
                                        local_gates=periods['total_direct_gate_evaluations']),
        preencoded_stopped_clock_controls=preencoded,
        analytic_root_cone_controls=root_cones,
        supplied_large_clock=dict(already_known_delay=large_delay, extraction=large,
                                  clock_constructor=False),
        ambiguous_control=ambiguous, inconsistent_control=inconsistent,
        recurring_marker_order_constraints=orders,
        new_snaperz_sweeps=sum(row['independent_verification']['sweeps'] for row in root_cones),
        new_snaperz_local_gates=sum(row['independent_verification']['local_gates'] for row in root_cones),
        new_snaperz_work_scope='independent verification of the existing root-cone identity only',
        operation_count_scope='exact arithmetic operations, not bit-operation or runtime bounds',
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
