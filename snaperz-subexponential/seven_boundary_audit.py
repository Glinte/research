"""Independent complete-cycle audit of the seven-cell boundary classification."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from seven_boundary_certificate import verify_certificate
from seven_boundary_cycles import boundary_cycle, boundary_state, count_channel_cycle, follow_to_boundary
from seven_cell_channel import first_return_channel
from seven_channel_followup import endpoint_return, intermediate_return


def audit():
    work, totals, examples = Counter(), Counter(), []
    claims = [(boundary_cycle(q, s, branch), q, s, branch, False)
              for q in range(5, 9) for s in range(8) for branch in (2, 3)]
    claims += [(count_channel_cycle(q, a), q, a // 5, 3, True)
               for q in range(5, 9) for a in range(20, 56, 5)]
    for claim, q, s, branch, channel in claims:
        source = claim['source']
        root = boundary_state(q, branch, 7 - branch + 5 * s)
        expected_boundary = {boundary_state(q, branch + 5*j, 7 - branch + 5*(s-j))
                             for j in range(s + 1)}
        state, period, visits, returns, boundaries = source, 0, 0, 0, set()
        first_root = None
        while period == 0 or state != source:
            if state[0] == state[1] == state[3] == state[6] == 1:
                boundaries.add(state)
            if state == root and first_root is None:
                first_root = period
            visits += state[-1] == 1
            state = reference_sweep(state, work)
            period += 1
            returns += state[0] == 1
            require(period <= 100000, 'complete-cycle ordinary replay cap')
        require((period, visits, returns) == (claim['period'], claim['terminal_visits'],
                                              claim['head_one_returns']), 'primitive cycle formula')
        require(boundaries == expected_boundary, 'complete boundary visit set')
        require(first_root is not None, 'boundary root reached')
        if channel:
            first = first_return_channel(q, source[5])
            b, e = first['endpoint'][2], first['endpoint'][-1]
            following = [endpoint_return(q, b, e), intermediate_return(q, b, e),
                         follow_to_boundary(q, b, e)]
            expected_time = first['elapsed'] + sum(step['elapsed'] for step in following)
            require(first_root == expected_time, 'first channel-to-boundary visit time')
            totals['channel_first_root_checks'] += 1
        totals['complete_cycle_replays'] += 1
        totals['boundary_states_checked'] += len(boundaries)
        if (not channel and (q, s, branch) in ((5, 0, 2), (6, 4, 3), (8, 7, 3))
                or channel and (q, source[5]) in ((5, 20), (8, 55))):
            examples.append(dict(source=source, mass=sum(source), period=period,
                                 terminal_visits=visits, boundary_returns=len(boundaries),
                                 first_boundary_root=first_root))

    q, s = 2**1000 + 5, 2**1000 + 3
    binary = boundary_cycle(q, s, 3)
    require(binary['period'] == (s+1)*(4*q*q + 5*q*s + 21*q + 5), 'expanded binary period identity')
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_cycles.py', 'seven_boundary_certificate.py',
             'seven_cell_channel.py', 'seven_channel_certificate.py',
             'seven_channel_followup.py', 'seven_followup_certificate.py',
             'six_return_certificate.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'binary_mass_retiming.py',
             'five_cell_audit.py', 'test_seven_boundary_cycles.py', 'seven_boundary_audit.py')
    return dict(
        source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in files},
        symbolic_certificate=verify_certificate(), ordinary_checks=dict(totals), reference_work=dict(work),
        examples=examples,
        binary_control=dict(q_bits=q.bit_length(), s_bits=s.bit_length(), mass_bits=binary['mass'].bit_length(),
                            period_bits=binary['period'].bit_length(),
                            terminal_count_bits=binary['terminal_visits'].bit_length(),
                            limitation='Formula and arithmetic control, not an enormous ordinary-orbit replay.'),
        scope='Two unbounded fixed-width-seven families; one original channel residue. Canonical counting remains open.')


if __name__ == '__main__':
    report = audit()
    destination = Path('results/seven-boundary-cycles.json')
    destination.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(checks=report['ordinary_checks'], reference=report['reference_work'],
                          binary=report['binary_control'], output=str(destination)), indent=2))
