"""Independent physical controls for the periodic contact-lift obstruction."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from contact_lift_obstruction import (CONTACT_RELATION, CONTROLLED_SIX,
    SILENT_EIGHT, LiftLimit, compile_lift, silent_product)
from contact_observer import primitive_period
from contact_product_lattice import determinant
from controlled_peak import delete, lift
from mass_prefix import compositions, project
from scalar_counter import _advance
from snaperz import states


def advance(state, work):
    work['ordinary_sweeps'] += 1
    work['ordinary_gates'] += max(0, len(state) - 1)
    out = list(state)
    _advance(out)
    return tuple(out)


def orbit(source, work):
    result, current = [], source
    while not result or current != source:
        if len(result) >= 100_000:
            raise RuntimeError('independent orbit cap')
        result.append(current)
        current = advance(current, work)
    return tuple(result)


def erasure(source, work):
    current, seen, events, elapsed = list(source), set(), [], 0
    while current and tuple(current) not in seen:
        if elapsed >= 1_000_000:
            raise RuntimeError('independent erasure cap')
        seen.add(tuple(current))
        work['erasure_sweeps'] += 1
        work['erasure_gates'] += len(current) - 1
        _advance(current)
        elapsed += 1
        if current[-1]:
            assert current[-1] == 1
            current.pop()
            events.append(elapsed)
    return dict(core=len(current), elapsed=elapsed, deletion_times=events)


def clip(source, retained, work):
    work['projection_source_coordinates'] += len(source)
    particles = [i for i, value in enumerate(source) for _ in range(value)]
    result = [0] * retained
    work['projection_particle_coordinates'] += len(particles) + retained
    for position in particles[:retained]:
        result[position] += 1
    return tuple(result)


def contacts(source, work):
    total, result = 0, []
    for k, value in enumerate(source, 1):
        total += value
        result.append(int(total == k))
    work['contact_coordinates'] += len(source)
    return tuple(result)


def graph_record(graph):
    return dict(**graph.summary(), cyclic_nodes=sorted(graph.cyclic_nodes),
                edges=[dict(source=node, target=target, control=control)
                       for node in graph.nodes for target, control in graph.edges[node]])


def audit():
    here = Path(__file__).resolve().parent
    fixtures = ('results/contact-lattice.json', 'results/controlled-peak-recursion.json')
    old_lattice, old_controlled = [json.loads((here / name).read_text()) for name in fixtures]
    names, historical_document_updates = set(), []
    for previous in (old_lattice['source_hashes'], old_controlled['source_sha256']):
        for name, digest in previous.items():
            current_digest = sha256((here / name).read_bytes()).hexdigest()
            if current_digest != digest and name.endswith('.md'):
                # Historical proof notes have subsequently acquired follow-up
                # sections. Reuse no numerical result from the old artifacts;
                # require every implementation hash to match and record this
                # documentation drift explicitly instead of hiding it.
                historical_document_updates.append(dict(path=name, historical_sha256=digest,
                                                        current_sha256=current_digest))
            else:
                assert current_digest == digest, name
            names.add(name)
    reference, graph_work, arithmetic = Counter(), Counter(), Counter()

    ordinary = orbit(CONTROLLED_SIX[0], reference)
    assert len(ordinary) == 16
    assert tuple(ordinary[t] for t in (0,1,13,14,15)) == CONTROLLED_SIX
    erasures = [erasure(source, reference) for source in CONTROLLED_SIX]
    assert all(result['core'] == 0 for result in erasures)
    rows = [contacts(source, reference) for source in CONTROLLED_SIX]
    assert all(sum(a*b for a,b in zip(row, CONTACT_RELATION)) == 0 for row in rows)
    assert all(any(row[k] for row in rows) for k in range(6))
    minor = determinant([row[:5] for row in rows], arithmetic)
    full_minor = determinant(rows + [contacts(ordinary[4], reference)], arithmetic)
    assert abs(minor) == abs(full_minor) == 1
    graph, ordinary_graph = compile_lift(CONTROLLED_SIX), compile_lift(CONTROLLED_SIX, upper_controls=('A',))
    assert graph.cyclic_nodes == frozenset(((0,2),(1,3),(2,2),(3,1),(4,1)))
    assert not graph.terminal_cyclic_nodes and not ordinary_graph.cyclic_nodes
    witness = dict(controlled_states=CONTROLLED_SIX, controls=('A','P','A','A','A'),
        contact_rows=rows, annihilator=CONTACT_RELATION, rank=5, quotient='Z',
        five_column_minor=minor, ordinary_cycle=ordinary, ordinary_period=16,
        ordinary_selected_phases=(0,1,13,14,15), omitted_unit_witness_phase=4,
        six_column_minor=full_minor, erasure_references=erasures,
        one_particle_graph=graph_record(graph), ordinary_one_particle_graph=graph_record(ordinary_graph))
    print('Six-cell loop, integer quotient, and all recurrent fibres verified', flush=True)

    silent = orbit(SILENT_EIGHT, reference)
    assert len(silent) == 5 and all(state[-1] == 0 for state in silent)
    assert tuple(clip(state, 6, reference) for state in silent) == CONTROLLED_SIX
    assert erasure(SILENT_EIGHT, reference)['core'] == 8
    products = []
    for width in range(9):
        checked = 0
        for suffix in states(width) if width else ((),):
            current, tail = silent_product(suffix), suffix
            for time in range(11):
                assert current == silent[time % 5] + tail
                assert clip(current, 6, reference) == CONTROLLED_SIX[time % 5]
                if time < 10:
                    current, tail = advance(current, reference), advance(tail, reference)
            checked += 1
        products.append(dict(suffix_width=width, sources=checked, tested_horizon=10))
    print('Silent eight-cell realization and every suffix through width eight verified', flush=True)

    fixed_core_products = []
    for width in range(9):
        checked = 0
        for parts in compositions(width) if width else ((),):
            suffix = tuple(value for part in parts for value in ((part,) + (0,) * (part - 1)))
            assert erasure(suffix, reference)['core'] == 0
            assert erasure(silent_product(suffix), reference)['core'] == 8
            checked += 1
        assert checked == (1 << (width - 1) if width else 1)
        fixed_core_products.append(dict(suffix_width=width, distinct_core_eight_sources=checked))

    small = []
    for width in range(2, 11):
        seen, counts = set(), Counter()
        for source in states(width):
            if source in seen:
                continue
            word = orbit(source, reference)
            seen.update(word)
            counts['ordinary_cycles'] += 1
            erodible = erasure(source, reference)['core'] == 0
            counts['erodible_cycles'] += int(erodible)
            for retained in range(1, width):
                projected = tuple(clip(state, retained, reference) for state in word)
                p = primitive_period(projected, reference)
                graph = compile_lift(projected[:p])
                graph_work.update(graph.work)
                assert graph.cyclic_nodes
                for time, state in enumerate(word):
                    upper = clip(state, retained + 1, reference)
                    _, r = delete(upper)
                    assert (time % p, r) in graph.cyclic_nodes
                    assert clip(state, retained, reference) == project(state, retained)
                if erodible:
                    assert graph.terminal_cyclic_nodes
                counts['projected_cycles'] += 1
                counts['erodible_projected_cycles'] += int(erodible)
                counts['shorter_projected_periods'] += int(p < len(word))
        small.append(dict(width=width, states=len(seen), **dict(counts)))
    print('Every actual projected cycle through physical width ten verified', flush=True)

    # A different proposed shortcut fails on an actual ordinary erodible
    # cycle: row/pair differences cannot peel all coordinate directions.
    peel_source = (1,1,1,1,1,3,0,0,1,2,1,0)
    peel_cycle = orbit(peel_source, reference)
    assert len(peel_cycle) == 14 and erasure(peel_source, reference)['core'] == 0
    peel_rows = [sum(value << k for k, value in enumerate(contacts(state, reference))) for state in peel_cycle]
    mask, stages = (1 << 12) - 1, []
    while True:
        remaining = {row & mask for row in peel_rows} | {0}
        units = 0
        for row in remaining:
            for k in range(12):
                arithmetic['peeling_pair_tests'] += 1
                bit = 1 << k
                if mask & bit and row ^ bit in remaining:
                    units |= bit
        if not units:
            break
        stages.append([k+1 for k in range(12) if units >> k & 1])
        mask ^= units
    assert mask == 3503
    peeling = dict(source=peel_source, ordinary_period=14, rows=peel_rows,
                   removed_stages=stages, unresolved_columns=[k+1 for k in range(12) if mask >> k & 1],
                   final_projected_rows=sorted(remaining))

    multiple = compile_lift(((1,),), upper_controls=('A',))
    assert len(multiple.cyclic_nodes) == 2 and multiple.terminal_cyclic_nodes
    capped = []
    for options in (dict(vertex_cap=15), dict(operation_cap=0), dict(operation_cap=300)):
        try:
            compile_lift(CONTROLLED_SIX, **options)
        except LiftLimit as error:
            capped.append(dict(options=options, status=str(error), work=error.work))
        else:
            raise AssertionError('expected an explicit construction cap')

    names.update(('contact_lift_obstruction.py', 'test_contact_lift_obstruction.py',
                  'contact_lift_audit.py', 'contact_observer.py', 'contact_product_lattice.py',
                  'erasure_profiles.py', 'erasure_marginal_clock.py', 'mass_prefix.py'))
    return dict(result='Periodic fibre compatibility excludes an erodible physical realization of a rank-deficient controlled loop',
                witness=witness, silent_realization_cycle=silent, product_controls=products,
                fixed_core_product_controls=fixed_core_products,
                small_actual_projections=small, actual_projection_graph_work=dict(graph_work),
                row_pair_peeling_counterexample=peeling, longer_period_lift_control=graph_record(multiple),
                capped_controls=capped, independent_reference_work=dict(reference), arithmetic_work=dict(arithmetic),
                historical_document_updates=historical_document_updates,
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in sorted(names)},
                fixture_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in fixtures},
                limitations=[
                    'The integer contact conjecture for ordinary erodible cycles remains open.',
                    'The supplied projected cyclic word is input; its discovery cost is not removed.',
                    'A terminal-visiting controlled fibre cycle is necessary, not sufficient, for an erodible ordinary completion.',
                    'The six-cell loop uses one genuine P edge; it is not an ordinary five-cycle.',
                    'The ordinary eight-cell realizations and all their independent extensions are nonerodible.',
                    'No subexponential canonical counting algorithm or general counting lower bound is established.',
                    'Selected operations are not full bit complexity or resident-memory measurements.',
                    'Exploratory searches and unit tests are outside the fresh audit work totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/contact-lift-obstruction.json').write_text(json.dumps(result, indent=2) + '\n')
    print('Reference:', result['independent_reference_work'], flush=True)
