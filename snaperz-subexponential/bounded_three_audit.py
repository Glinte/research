"""Independent finite audit of the all-width bounded-three normal form."""

from collections import Counter
import hashlib
import json
from math import comb
from pathlib import Path

from bounded_three import NormalForm, recognize, advance, cycle_counts
from scalar_counter import _advance
from snaperz import states


def complete_catalogues(max_width):
    records = []
    for width in range(1, max_width+1):
        seen, counts = set(), Counter()
        max_run, witness = 0, None
        all_cycles, accepted = 0, 0
        for root in states(width):
            if root in seen:
                continue
            orbit, state = [], list(root)
            while tuple(state) not in seen:
                x = tuple(state)
                seen.add(x)
                orbit.append(x)
                _advance(state)
            assert tuple(state) == root
            all_cycles += 1
            capped = [max(x) <= 3 for x in orbit]
            bounded = all(capped)
            if bounded:
                counts[len(orbit)] += 1
            else:
                start = capped.index(False)
                run = 0
                for offset in range(1, len(orbit)+1):
                    i = (start+offset) % len(orbit)
                    run = run+1 if capped[i] else 0
                    if run > max_run:
                        max_run = run
                        witness = orbit[(i-run+1) % len(orbit)]
            for phase, x in enumerate(orbit):
                form = recognize(x)
                assert (form is not None) == bounded
                if form is None:
                    continue
                accepted += 1
                period = len(orbit)
                assert form.period == period
                assert form.state_at(0) == x
                duration = 10**40+17
                assert form.state_at(duration) == orbit[(phase+duration) % period]
                laps, residual = divmod(duration, period)
                visits = laps*sum(y[-1] for y in orbit)+sum(
                    orbit[(phase+t) % period][-1] for t in range(residual))
                assert form.terminal_visits(duration) == visits
        result = cycle_counts(width)
        assert len(seen) == comb(2*width, width)//(width+1)
        assert result['cycles'] == {p: counts[p] for p in result['cycles']}
        assert result['states'] == accepted
        records.append(dict(
            width=width, catalan_states=len(seen), all_cycles=all_cycles,
            bounded_states=accepted, bounded_cycles=dict(sorted(counts.items())),
            maximum_transient_capped_run=max_run, transient_witness=witness,
            sweep_evaluations=len(seen), gate_evaluations=len(seen)*(width-1),
            recognized_inputs=len(seen), recognized_input_coordinates=width*len(seen),
            long_power_and_terminal_controls=accepted))
    return records


def leading_signal_control():
    """Overapproximate the unseen suffix by an arbitrary fourth value 0..3."""
    from itertools import product
    vertices = {x for x in product(range(4), repeat=3)
                if all(sum(x[:k]) >= k for k in range(1, 4))}
    edges = {x: [] for x in vertices}
    for x in vertices:
        for fourth in range(4):
            y = list(x)+[fourth]
            _advance(y)
            if tuple(y[:3]) in vertices:
                edges[x].append((fourth, tuple(y[:3])))
    reachable = {}
    for x in vertices:
        found, queue = {x}, [x]
        for y in queue:
            for _, z in edges[y]:
                if z not in found:
                    found.add(z)
                    queue.append(z)
        reachable[x] = found
    seen, components = set(), []
    for x in sorted(vertices):
        if x in seen:
            continue
        component = {y for y in reachable[x] if x in reachable[y]}
        seen |= component
        if len(component) == 1 and not any(y == x for _, y in edges[x]):
            continue
        components.append(component)
    expected = [
        {(1, 1, 1), (1, 1, 2), (2, 0, 1), (1, 2, 0), (3, 0, 0), (2, 1, 0)},
        {(2, 2, 0), (1, 2, 1), (1, 2, 2), (3, 0, 1)}]
    assert components == expected
    return dict(prefix_vertices=len(vertices),
                candidate_edges=4*len(vertices),
                gate_evaluations=12*len(vertices),
                recurrent_components=[sorted(c) for c in components],
                recurrent_edges=[dict(source=x, fourth=d, target=y)
                                 for c in components for x in sorted(c)
                                 for d, y in edges[x] if y in c])


def large_controls():
    form = NormalForm(((4093, 2), (4, 1), (5898, 0)), 5, 3)
    x = form.state_at(0)
    assert len(x) == 10000
    assert recognize(x) == form
    duration = 10**1000+1234567
    result = advance(x, duration)
    orbit, state = [], list(x)
    for _ in range(form.period):
        orbit.append(tuple(state))
        _advance(state)
    assert tuple(state) == x
    laps, residual = divmod(duration, len(orbit))
    expected_visits = laps*sum(y[-1] for y in orbit)+sum(y[-1] for y in orbit[:residual])
    assert result['endpoint'] == orbit[residual]
    assert result['terminal_visits'] == expected_visits
    assert result['terminal_parity'] == expected_visits % 2

    n, work = 10000, {}
    counts = cycle_counts(n, work)
    q = [1, 0, 0, 0]
    for i in range(4, n+1):
        q.append(q[-1]+3*q[i-4])
    expected_counts = {1: 0, 2: 0, 3: (q[n]+q[n-1])//3, 5: 0,
                       6: q[n-2]//3, 15: sum(q[n-5:n-2])//3}
    assert counts['cycles'] == expected_counts
    assert counts['states'] == sum(a*q[n-i] for i, a in enumerate((1, 1, 2, 5, 5, 5)))
    return dict(
        supplied_power=dict(
            width=len(x), shields=form.shields, tail_width=5, tail_phase=3,
            duration_expression='10**1000+1234567', duration_bits=duration.bit_length(),
            endpoint_sha256=hashlib.sha256(bytes(result['endpoint'])).hexdigest(),
            terminal_visits_hex=hex(expected_visits), terminal_parity=expected_visits % 2,
            constructor_sweeps=0, constructor_input_coordinates=len(x),
            constructor_output_coordinates=len(x),
            independent_sweeps=len(orbit), independent_gates=len(orbit)*(len(x)-1)),
        supplied_width_counts=dict(
            width=n, fast_work=work,
            independent_recurrence_additions=n-3,
            independent_recurrence_constant_products=n-3,
            states_bits=counts['states'].bit_length(),
            states_hex=hex(counts['states']),
            cycle_counts_hex={p: hex(c) for p, c in counts['cycles'].items()}))


def audit():
    catalogues = complete_catalogues(13)
    signals = leading_signal_control()
    controls = large_controls()
    here = Path(__file__).resolve().parent
    sources = ('bounded_three.py', 'bounded_three_audit.py', 'test_bounded_three.py',
               'snaperz.py', 'scalar_counter.py')
    return dict(
        complete_catalogues=catalogues, leading_signal_control=signals,
        large_controls=controls,
        fresh_work=dict(
            catalogue_states=sum(r['catalan_states'] for r in catalogues),
            catalogue_sweeps=sum(r['sweep_evaluations'] for r in catalogues),
            catalogue_gates=sum(r['gate_evaluations'] for r in catalogues),
            recognized_input_coordinates=sum(r['recognized_input_coordinates'] for r in catalogues),
            accepted_power_controls=sum(r['long_power_and_terminal_controls'] for r in catalogues),
            other_control_gates=signals['gate_evaluations']+controls['supplied_power']['independent_gates']),
        source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                       for name in sources},
        scope=[
            'The all-width classification follows from the pulse proof, not finite enumeration.',
            'The supplied power uses no orbit catalogue; validation traverses its short period.',
            'Catalogue and recurrence controls are charged separately from the fast constructors.',
            'Preliminary explorations through widths 12/13 and unit tests are outside fresh_work.',
            'No bound is claimed for all transient capped intervals.',
            'No subexponential canonical counting algorithm follows.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
