"""Complete-cycle audit of six-cell entrances, first returns and counts."""

import argparse
from bisect import bisect_right
from collections import Counter
import hashlib
import json
from math import comb
from pathlib import Path

from five_cell_audit import compositions, reference_sweep, require
from four_cell_dynamics import section_prefix, section_return
from six_cell_returns import (corridor_exit, count_orbit, enter_section,
                              first_return, in_section, smaller_piece)
from six_return_certificate import certificate, verify_certificate


def audit(max_mass=30, big_bits=1000):
    cases = certificate()
    result = {'certificate': verify_certificate(cases)}
    result['certificate']['sha256'] = hashlib.sha256(
        json.dumps(cases, separators=(',', ':')).encode()).hexdigest()
    reference_work, query_work, count_work, totals = Counter(), Counter(), Counter(), Counter()
    rows, max_explicit, max_jumps = [], 0, 0
    for mass in range(max_mass + 1):
        unseen = set(compositions(6, mass))
        cycles, longest, most_returns = 0, 0, 0
        # The composition order is lexicographic. One pass selects the
        # same representatives as repeated min(unseen), without rescanning
        # the complete remaining shell for every short cycle.
        for source in compositions(6, mass):
            if source not in unseen:
                continue
            current = source
            states, prefix, heads, section = [], [0], [], []
            while not states or current != source:
                require(current in unseen, 'reference cycle closure')
                unseen.remove(current)
                time = len(states)
                states.append(current)
                prefix.append(prefix[-1] + (current[-1] == 1))
                if current[0] == 1:
                    if in_section(current[1:]):
                        section.append((time, len(heads)))
                    heads.append(time)
                current = reference_sweep(current, reference_work)
            period, visits = len(states), prefix[-1]
            counted = count_orbit(source, count_work)
            require((counted['period'], counted['terminal_visits']) == (period, visits),
                    'exact counter')
            most_returns = max(most_returns, counted['section_returns'])
            section_times = [time for time, _ in section]
            for index, time in enumerate(heads):
                z = states[time][1:]
                if smaller_piece(z):
                    totals['smaller_piece_head_states'] += 1
                    continue
                local = Counter()
                actual = first_return(z, local) if in_section(z) else enter_section(z, local)
                query_work.update(local)
                max_explicit = max(max_explicit, local['section_returns'])
                max_jumps = max(max_jumps, local['corridor_jumps'])
                if section:
                    position = bisect_right(section_times, time)
                    target_time, target_head = section[position % len(section)]
                    elapsed = (target_time - time) % period or period
                    head_returns = (target_head - index) % len(heads) or len(heads)
                    count = prefix[target_time] - prefix[time]
                    if target_time <= time:
                        count += visits
                    expected = dict(kind='section', tail=states[target_time][1:],
                                    elapsed=elapsed, terminal_visits=count,
                                    head_one_returns=head_returns)
                else:
                    expected = dict(kind='short', tail=z, elapsed=period,
                                    terminal_visits=visits, head_one_returns=len(heads))
                require(actual == expected, 'first-passage endpoint/clock/readout')
                totals['checked_passages'] += 1
            cycles += 1
            longest = max(longest, period)
            totals['states'] += period
        totals['cycles'] += cycles
        rows.append(dict(mass=mass, states=comb(mass + 5, 5), cycles=cycles,
                         maximum_period=longest, maximum_counter_returns=most_returns))
    require(totals['states'] == comb(max_mass + 6, 6), 'full-shell cardinality')
    result['complete_shells'] = dict(maximum_mass=max_mass, totals=dict(totals), rows=rows,
                                    maximum_explicit_returns=max_explicit,
                                    maximum_corridor_jumps=max_jumps,
                                    reference_work=dict(reference_work),
                                    return_query_work=dict(query_work), count_work=dict(count_work))

    big, work = 2**big_bits, Counter()
    kinds, max_explicit, max_jumps, max_clock_bits = Counter(), 0, 0, 0
    for box, _, _ in cases:
        z = tuple(low if high is not None else (i + 1) * big + low
                  for i, (low, high) in enumerate(box))
        local = Counter()
        answer = enter_section(z, local)
        if answer['kind'] == 'section':
            require(in_section(answer['tail']), 'binary entrance')
        require(sum(answer['tail']) == sum(z), 'binary conservation')
        require(local['section_returns'] <= 12 and local['corridor_jumps'] <= 1,
                'binary entrance work')
        max_explicit = max(max_explicit, local['section_returns'])
        max_jumps = max(max_jumps, local['corridor_jumps'])
        max_clock_bits = max(max_clock_bits, answer['elapsed'].bit_length())
        kinds[answer['kind']] += 1
        work.update(local)
    # Actual S inputs whose first return contains an enormous corridor.
    bridge_controls, bridge_reference = [], Counter()
    for residue in range(4):
        a, b, c = big + residue, 8, 2 * big + 6
        source = (c + 4, 0, a + 1, 3, b - 4)
        require(in_section(source), 'bridge source section')
        actual = first_return(source, work)
        y, initial_clock = section_return(source, bridge_reference)
        initial_visits = section_prefix(source, initial_clock, bridge_reference)
        require(y == (1, a, 3, b, c), 'bridge arrival')
        macro_clock, macro_visits = 0, 0
        for _ in range(6):
            macro_visits += section_prefix(y, y[0] + 1, bridge_reference)
            y, elapsed = section_return(y, bridge_reference)
            macro_clock += elapsed
        remaining = corridor_exit(y, work)
        require(actual['tail'] == remaining['tail'], 'binary macro endpoint')
        require(actual['elapsed'] == initial_clock + macro_clock + remaining['elapsed'],
                'binary macro clock')
        require(actual['terminal_visits'] == initial_visits + macro_visits
                + remaining['terminal_visits'], 'binary macro readout')
        require(actual['head_one_returns'] == 7 + remaining['head_one_returns'],
                'binary macro return count')
        bridge_controls.append(dict(residue=residue, mass_bits=(sum(source) + 1).bit_length(),
                                    elapsed_bits=actual['elapsed'].bit_length(),
                                    omitted_return_bits=actual['head_one_returns'].bit_length(),
                                    terminal_count_bits=actual['terminal_visits'].bit_length()))
    result['binary_controls'] = dict(certificate_boxes=len(cases), outcomes=dict(kinds),
                                     maximum_explicit_returns=max_explicit,
                                     maximum_corridor_jumps=max_jumps,
                                     maximum_entrance_clock_bits=max_clock_bits,
                                     first_return_bridges=bridge_controls,
                                     algorithm_work=dict(work),
                                     independent_seven_return_work=dict(bridge_reference))
    root = Path(__file__).resolve().parent
    files = ('six_return_certificate.py', 'six_cell_returns.py', 'six_return_audit.py',
             'test_six_cell_returns.py', 'five_cell_certificate.py', 'five_cell_audit.py',
             'five_cell_dynamics.py', 'four_cell_dynamics.py', 'quadratic_five_cell.py',
             'binary_mass_retiming.py', 'snaperz.py')
    result['source_sha256'] = {
        name: hashlib.sha256((root / name).read_bytes()).hexdigest() for name in files}
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--max-mass', type=int, default=30)
    parser.add_argument('--big-bits', type=int, default=1000)
    parser.add_argument('--output', type=Path, default=Path('results/six-cell-arithmetic-section.json'))
    args = parser.parse_args()
    if args.max_mass < 0 or args.big_bits < 4:
        parser.error('nonnegative mass limit and at least four binary bits required')
    report = audit(args.max_mass, args.big_bits)
    args.output.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(dict(totals=report['complete_shells']['totals'],
                          binary_bridges=report['binary_controls']['first_return_bridges'],
                          output=str(args.output)), indent=2))
