"""Apply the settling theorem to saved, independently checked clock inputs.

Only algebraic controls are newly simulated. All Snaperz clock labels
come from the named prior artifact after checking its complete source list.
"""

import hashlib
import json
from pathlib import Path

from algebraic_settling import finite_horizon_control, noninvertible_control, sharp_timer


def main():
    here = Path(__file__).resolve().parent
    prior_name = 'results/stopped-root-basin.json'
    prior_bytes = (here / prior_name).read_bytes()
    prior = json.loads(prior_bytes)
    for name, expected in prior['source_sha256'].items():
        if hashlib.sha256((here / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'prior stopped-clock source changed: {name}')

    rows = []
    earlier = dict(discovery_sweeps=0, discovery_gates=0, stopped_sweeps=0,
                   stopped_gates=0, erasure_sweeps=0, erasure_gates=0)
    for group in ('canonical_section_controls', 'canonical_ones_controls'):
        for index, row in enumerate(prior[group]):
            comparison = row['comparison']
            state, stopped, erasure = comparison['start'], comparison['stopped'], comparison['erasure']
            assert state[-1] == 1 and state == comparison['prefix'] + [1]
            assert stopped['status'] == 'root' and erasure['status'] == 'complete'
            assert stopped['events'] == erasure['departures']
            assert stopped['first_event'] == stopped['events'][0]
            assert stopped['absorption_time'] == stopped['events'][-1] == erasure['elapsed_ticks']
            if 'discovery' in row:
                discovery = row['discovery']
                assert discovery['source'] == state
                assert discovery['longest_run'] == stopped['first_event']
                earlier['discovery_sweeps'] += discovery['sweeps']
                earlier['discovery_gates'] += discovery['gates']
                entrance = dict(kind='canonical_phase', phase=discovery['phase'])
            else:
                assert state == [1] * len(state)
                entrance = dict(kind='all_ones')
            earlier['stopped_sweeps'] += stopped['sweeps']
            earlier['stopped_gates'] += stopped['gates']
            earlier['erasure_sweeps'] += erasure['work']['sweep_ticks']
            earlier['erasure_gates'] += erasure['work']['local_gates']
            rows.append(dict(prior_group=group, prior_index=index, width=len(state), entrance=entrance,
                             terminal_bit_monomial_dimension_floor=stopped['first_event'],
                             full_endpoint_monomial_dimension_floor=stopped['absorption_time'],
                             uniform_automorphism_rational_readout_possible=False))

    timers = [sharp_timer(d, signed) for signed in (False, True) for d in (1, 2, 4, 8, 16)]
    finite = [finite_horizon_control(tau, horizon) for tau, horizon in ((3, 5), (8, 16), (17, 32))]
    irreversible = [noninvertible_control(tau) for tau in (1, 2, 8, 16, 32)]
    sources = ('algebraic_settling.py', 'algebraic_settling_audit.py',
               'test_algebraic_settling.py', 'algebraic-settling-obstruction.md',
               'monomial_readout_bounds.py', 'monomial-readout-obstruction.md',
               'rational_readout_bounds.py', 'linear_orbit_obstruction.py', prior_name)
    result = dict(
        scope='Uniform all-time rational readouts of settling runs; horizon-specific and irreversible polynomial constructions are outside the exclusion.',
        prior_clock_source=dict(path=prior_name, sha256=hashlib.sha256(prior_bytes).hexdigest(),
                                verified_source_files=len(prior['source_sha256'])),
        earlier_selected_control_work=earlier,
        new_snaperz_sweeps=0,
        stopped_clock_constraints=rows,
        sharp_monomial_controls=timers,
        finite_horizon_escapes=finite,
        irreversible_polynomial_escapes=irreversible,
        new_literal_monomial_steps=sum(row['literal_monomial_steps'] for row in timers),
        new_literal_quadratic_steps=sum(row['literal_quadratic_steps'] for row in irreversible),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
