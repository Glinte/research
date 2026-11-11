"""Independent scalar checks of checkpoint clocks and exact cardinalities."""

from collections import Counter
import hashlib
import json
from math import isqrt
from pathlib import Path

from dilation_sections import (balanced_section, balanced_cardinality,
                               literal_return, unpack_balanced)
from scalar_counter import _advance


def reference_decode(weights, source):
    # Recognize by each block's mass, independently of the decoder's
    # first-coordinate modular test.
    offset, used, mass, result = 0, 0, 0, []
    for weight in weights:
        block = source[offset:offset+weight]
        total = sum(block)
        if total % weight:
            return None
        value = total//weight
        expected = [0]*weight if value == 0 else [total-weight+1]+[1]*(weight-1)
        if list(block) != expected:
            return None
        used += weight
        mass += total
        if mass < used:
            return None
        result.append(value)
        offset += weight
    return tuple(result) if mass == used else None


def reference_lap(width, weights):
    root = [width]+[0]*(width-1)
    source, period, visits, records, work = root.copy(), 0, 0, [], Counter()
    while True:
        word = reference_decode(weights, source)
        work['membership_cell_budget'] += width
        if word is not None:
            records.append((period, word, visits))
        visits += source[-1]
        _advance(source)
        period += 1
        work['source_sweeps'] += 1
        work['source_gates'] += width-1
        if source == root:
            break
        assert period < 2000000, 'explicit reference audit cap expired'
    records.append((period, reference_decode(weights, source), visits))
    epsilon = 0
    if period % 2 == 0:
        source = root.copy()
        for _ in range(period//2):
            _advance(source)
            work['midpoint_sweeps'] += 1
            work['midpoint_gates'] += width-1
        epsilon = source[-1]
    return records, epsilon, dict(work)


def audit_width(width):
    grain = isqrt(width)
    section = balanced_section(width, grain)
    records, epsilon, reference_work = reference_lap(width, section.weights)
    work, clocks = {}, []
    for (time, word, visits), (next_time, next_word, next_visits) in zip(records, records[1:]):
        event = literal_return(section, word, next_time-time, work)
        assert (event.endpoint, event.elapsed, event.terminal_visits) == (
            next_word, next_time-time, next_visits-visits)
        small_word, bit = unpack_balanced(width, grain, section.encode(word))
        clocks.append(dict(start=time, reduced_state=small_word, remainder_bit=bit,
                           elapsed=event.elapsed, terminal_visits=event.terminal_visits))
    period, _, visits = records[-1]
    assert epsilon == (0 if width == 1 else visits % 2)
    assert work['source_sweeps'] == period
    dp_work = {}
    cardinality = section.cardinality(dp_work)
    assert cardinality == balanced_cardinality(width, grain) and len(clocks) <= cardinality
    return dict(width=width, grain=grain, section_size=cardinality,
                reduced_width=(width+grain-1)//grain, period=period,
                terminal_visits=visits, epsilon=epsilon,
                pulses=(1+epsilon)*period-width+1,
                section_returns=len(clocks), largest_gap=max(e['elapsed'] for e in clocks),
                return_records=clocks, construction_work=work,
                reference_work=reference_work, cardinality_work=dp_work)


def ordinary_orbit(root, work):
    source, result = list(root), []
    while not result or tuple(source) != root:
        result.append(tuple(source))
        _advance(source)
        work['ordinary_cycle_sweeps'] += 1
        work['ordinary_cycle_gates'] += len(root)-1
        assert len(result) <= 10000
    return result


def driven_counterexample():
    head = (1, 1, 3, 1, 0, 2)
    before, after = (2, 1, 1, 1, 1, 0), (4, 0, 0, 1, 1, 0)
    source = list(head+(0,)+before+(0,))
    reference = list(head+(0, 2, 0, 0))
    peak, work = max(source), Counter()
    for _ in range(30):
        assert tuple(source[:6]) == tuple(reference[:6])
        _advance(source)
        _advance(reference)
        peak = max(peak, max(source))
        work['interval_sweeps'] += 2
        work['interval_gates'] += len(source)+len(reference)-2
    assert tuple(source) == head+(0,)+after+(0,)
    left, right = ordinary_orbit(before, work), ordinary_orbit(after, work)
    assert set(left).isdisjoint(right)
    return dict(before=before, after=after, elapsed=30, maximum_during_interval=peak,
                before_ordinary_period=len(left), after_ordinary_period=len(right), work=dict(work))


def main():
    rows = [audit_width(width) for width in range(1, 41)]
    large = []
    for width, grain in ((256, 16), (1024, 32), (4096, 64)):
        work = {}
        cardinality = balanced_section(width, grain).cardinality(work)
        assert cardinality == balanced_cardinality(width, grain)
        large.append(dict(width=width, grain=grain, cardinality=cardinality, work=work))
    here = Path(__file__).parent
    sources = ('dilation_sections.py', 'dilation_sections_audit.py',
               'test_dilation_sections.py', 'dilation-sections.md', 'snaperz.py', 'scalar_counter.py')
    result = dict(scope='Exact checkpoint reduction; return construction remains literal',
                  canonical_controls=rows, large_cardinality_checks=large,
                  driven_counterexample=driven_counterexample(),
                  preliminary_work='Earlier native-background, dilation and root-family probes informed the research choice; their search costs are excluded from this fresh validation.',
                  source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                                 for name in sources})
    (here/'results'/'dilation-sections.json').write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps(dict(canonical_widths=len(rows),
                         literal_construction_sweeps=sum(r['construction_work']['source_sweeps'] for r in rows),
                         largest_controls=[{k:v for k,v in r.items() if k != 'return_records'} for r in rows[-3:]],
                         large_cardinality_checks=large,
                         driven_counterexample=result['driven_counterexample']), indent=2))


if __name__ == '__main__':
    main()
