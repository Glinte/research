"""Whole-cell first-event rank, with an explicit known-time guard.

These witnesses promise a finite first event, not complete erodibility.
Their endpoint fibre clocks are all 2k, a scalar separation control.
"""

from itertools import product
import json
from pathlib import Path

from first_deletion_obstruction import guard, guarded_phase, literal_event
from inverse_silence_counting import easy_fibre_clock
from physical_power_rank import is_catalan, witness
from template_synthesis import prefix_color
from cubic_boolean_invariants import second_color


def event_witness(bits, power=None, padding=0):
    inner = witness(bits, power, padding)
    k = inner['power']
    # The inner construction gives I^k(source)=target, so A^k(target)=source.
    before = guard(inner['target'], k)
    after = guarded_phase(inner['source'], k, k)
    assert is_catalan(before) and is_catalan(after)
    assert prefix_color(before[:3]) == second_color(before) == 0
    assert prefix_color(after[:3]) == second_color(after) == 0
    return {'bits': inner['bits'], 'delay': k, 'width': len(before),
            'cut': k+2+inner['cut'], 'input': before, 'output': after,
            'inner_width': inner['width'], 'constructor_work': inner['work']}


def audit_width(r, power=None, padding=0, all_crosses=True):
    rows = [event_witness(bits, power, padding) for bits in product((0, 1), repeat=r)]
    cut, k, n = rows[0]['cut'], rows[0]['delay'], rows[0]['width']
    assert len({row['input'][:cut] for row in rows}) == 1
    assert len({row['input'][cut:] for row in rows}) == 2**r
    assert len({row['output'][:cut] for row in rows}) == 2**r
    assert len({row['output'][cut:] for row in rows}) == 1
    clock_sweeps = clock_gates = 0
    for row in rows:
        elapsed, endpoint = literal_event(row['input'], k)
        assert elapsed == k and endpoint == row['output']
        clock, cost = easy_fibre_clock(endpoint)
        assert clock == 2*k
        clock_sweeps += cost['inverse_sweeps']
        clock_gates += cost['inverse_gates']
        if k >= 15:
            assert row['input'][1:17] == (0,)*16
            residual = (row['input'][0]-16,)+row['input'][17:]
            assert is_catalan(residual)
    crosses = 0
    if all_crosses:
        for i, row in enumerate(rows):
            for j, column in enumerate(rows):
                before = row['input'][:cut]+column['input'][cut:]
                after = row['output'][:cut]+column['output'][cut:]
                assert before == column['input'] and after == row['output']
                assert (after == column['output']) == (i == j)
                crosses += 1
    return {'bits': r, 'delay': k, 'width': n, 'physical_cut': cut,
            'identity_submatrix_size': 2**r, 'cross_pairs_checked': crosses,
            'every_input_on_sixteen_zero_section': k >= 15,
            'all_output_fibre_clocks': 2*k,
            'work': {'constructor_inverse_sweeps': k*len(rows),
                     'constructor_flux_evaluations': k*len(rows)*(rows[0]['inner_width']-1),
                     'literal_first_event_sweeps': k*len(rows),
                     'literal_first_event_gates': k*len(rows)*(n-1),
                     'scalar_clock_prefix_sweeps': clock_sweeps,
                     'scalar_clock_prefix_gates': clock_gates}}


def audit():
    return {
        'theorem': 'For r>=1, k>=6r+1 and n>=6k+13r+20, the first-event relation has whole-cell spatial rank >=2^r at cut 2k+2r+9',
        'promise': 'all cross inputs and outputs Catalan with chi=eta=0; every input first event exactly k; complete erodibility not asserted',
        'linear_power': 'n>=81 permits rank>=2^floor((n-32)/49), with k=6r+2 supplied',
        'scalar_separation': 'Every target has fibre clock exactly 2k despite the endpoint-relation rank',
        'controls': [audit_width(r) for r in range(1, 9)],
        'padded_control': audit_width(4, padding=9),
        'minimum_delay_control': audit_width(3, power=19),
        'limitations': ['not an erodible-only or canonical-only relation bound',
                        'not a scalar-clock representation or counting-time lower bound',
                        'nonlinear implicit evaluation and other contraction orders remain open'],
    }


if __name__ == '__main__':
    import sys
    output = json.dumps(audit(), indent=2)+'\n'
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(output)
    else:
        print(output, end='')
