"""Independent scalar, lattice and sparse-certificate checks for odd cycles."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from bounded_four_wave import wave_state
from contact_lattice import ContactLattice
from contact_product_lattice_audit import lattice_contains
from odd_cycle_wave_contacts import OddCycleWaveContacts
from phase_contact_torsion_audit import contacts, modular_rank
from scalar_counter import _advance


def residue_mask(form, time, work):
    """Independent residue-cell incidence, with endpoint in the last bit."""
    mask, offset = 1 << (form.rank - 1), 0
    for cycle in form.cycles:
        for a, b in zip(cycle, cycle[1:] + cycle[:1]):
            first, second = time % a, time % b
            work['residue_edge_checks'] += 1
            if first == second == 0:
                mask |= 1 << offset
            elif first and second:
                mask |= 1 << (offset + 1 + (first - 1) * (b - 1) + second - 1)
            offset += 1 + (a - 1) * (b - 1)
    return mask


def audit():
    rng = Random(11057)
    reference, arithmetic = Counter(), Counter()
    components, full, structural, large_controls = [], [], [], []
    small_cycles = (((2, 5, 11),), ((2, 5, 17),))
    structural_cycles = (((2, 5, 11, 17, 23),), ((2, 5, 11), (17, 23, 29)))
    widths = set()
    for cycles in small_cycles + structural_cycles:
        for cycle in cycles:
            widths.update((a * b + 8) // 3 for a, b in zip(cycle, cycle[1:] + cycle[:1]))
    literal_components = {}
    for width in sorted(widths):
        period = 3 * width - 8
        current, head_word = list(wave_state(width)), []
        start, seen = tuple(current), set()
        for time in range(period):
            assert tuple(current) not in seen
            seen.add(tuple(current))
            row = contacts(current, reference)
            assert row == (int(time % 3 == 2),) + (0,) * (width - 2) + (1,)
            assert current[-1] == 0 and max(current) <= 4
            head_word.append(row[0])
            _advance(current)
            reference['component_sweeps'] += 1
            reference['component_gates'] += width - 1
        assert tuple(current) == start
        literal_components[width] = head_word
        components.append(dict(width=width, period=period, distinct_phases=len(seen)))

    for cycles in small_cycles:
        form = OddCycleWaveContacts(cycles)
        current, rows = list(form.state_at()), []
        root = tuple(current)
        lattice = ContactLattice(form.rank)
        for time in range(form.period):
            assert time == 0 or tuple(current) != root
            reference['product_return_coordinates'] += form.width
            actual, heads, offset = contacts(current, reference), [], 0
            for edge in form.groups[0]:
                for _ in range(edge.heads):
                    assert actual[offset + 1:offset + edge.width] == (0,) * (edge.width - 2) + (1,)
                    heads.append(actual[offset])
                    offset += edge.width
            row = tuple(heads) + (1,)
            assert (tuple(heads),) == form.reduced_row(time)
            rows.append(row)
            lattice.add(sum(value << i for i, value in enumerate(row)))
            _advance(current)
            reference['product_sweeps'] += 1
            reference['product_gates'] += form.width - 1
        assert tuple(current) == root and lattice.rank == form.rank and lattice.index == 2
        ranks = {p: modular_rank(rows, p, arithmetic) for p in (2, 3, 5, 7)}
        assert ranks[2] == form.rank - 1 and all(ranks[p] == form.rank for p in (3, 5, 7))
        for _ in range(200):
            vector = [rng.randrange(-20, 21) for _ in range(form.rank)]
            arithmetic['candidate_coordinates'] += len(vector)
            assert form.contains_reduced((vector[:-1],), vector[-1]) == lattice_contains(
                vector, lattice.basis, arithmetic)
        witness_controls = []
        for index in range(form.head_counts[0]):
            coefficients = form.torsion_witness(0, index)
            combined = [sum(value * rows[time][j] for time, value in coefficients.items())
                        for j in range(form.rank)]
            arithmetic['literal_witness_coordinates'] += len(coefficients) * form.rank
            assert combined == [2 if j == index else 0 for j in range(form.rank)]
            assert not form.contains_sparse(((0, index, 1),))
            witness_controls.append(dict(index=index, coefficients=coefficients))
        full.append(dict(cycles=cycles, width=form.width, period=form.period,
                         head_counts=form.head_counts, rank=form.rank, free_rank=form.free_rank,
                         integer_index=lattice.index, modular_ranks=ranks, membership_checks=200,
                         all_head_witnesses=witness_controls, constructor_work=dict(form.work),
                         integer_basis_work=lattice.work))

    for cycles in structural_cycles:
        form = OddCycleWaveContacts(cycles, operation_cap=10_000_000)
        singleton_checks, witnesses, global_offset = 0, [], 0
        base_mask = residue_mask(form, 0, arithmetic)
        for group_index, group in enumerate(form.groups):
            size = form.head_counts[group_index]
            outside = base_mask & ~(((1 << size) - 1) << global_offset)
            local_offset = 0
            for edge_index, edge in enumerate(group):
                for cell in range(edge.heads):
                    first, second = edge.cell(cell)
                    time = form.singleton_time(group_index, edge_index, first, second)
                    assert residue_mask(form, time, arithmetic) == outside | (1 << (global_offset + local_offset + cell))
                    singleton_checks += 1
                local_offset += edge.heads
            length = len(group)
            three = (0, 0, 0) + tuple(j % 2 for j in range(3, length))
            time = form.crt_time(group_index, three)
            positions = (0, group[0].heads, size - group[-1].heads)
            assert residue_mask(form, time, arithmetic) == outside | sum(1 << (global_offset + j) for j in positions)
            for index in (0, size // 2, size - 1):
                coefficients = form.torsion_witness(group_index, index)
                combined = [0] * form.rank
                for time, value in coefficients.items():
                    actual = []
                    for other_group in form.groups:
                        for edge in other_group:
                            for j in range(edge.heads):
                                # Compare formula rows with independently swept components.
                                actual.append(literal_components[edge.width][(time + edge.phase(j)) % edge.period])
                    assert tuple(actual) == tuple(v for word in form.reduced_row(time) for v in word)
                    for j, bit in enumerate(actual + [1]):
                        combined[j] += value * bit
                    arithmetic['component_witness_coordinates'] += len(actual) + 1
                assert combined == [2 if j == global_offset + index else 0 for j in range(form.rank)]
                witnesses.append(dict(group=group_index, index=index, coefficients=coefficients))
            global_offset += size
        structural.append(dict(cycles=cycles, width=form.width, period=form.period,
                               head_counts=form.head_counts, rank=form.rank, free_rank=form.free_rank,
                               torsion_rank=form.torsion_rank, torsion_order=form.torsion_order,
                               independently_checked_singletons=singleton_checks,
                               sparse_witnesses=witnesses, constructor_work=dict(form.work),
                               product_orbit_traversed=False))

    # Four independent odd cycles: certify 2^4 torsion without the product orbit.
    cycles = ((2, 5, 11), (17, 23, 29), (41, 47, 53), (59, 71, 83))
    form = OddCycleWaveContacts(cycles, operation_cap=10_000_000)
    witnesses, offset = [], 0
    for group, size in enumerate(form.head_counts):
        index = size // 2
        coefficients = form.torsion_witness(group, index)
        combined = [0] * form.rank
        for time, value in coefficients.items():
            row = tuple(v for word in form.reduced_row(time) for v in word) + (1,)
            combined = [a + value * b for a, b in zip(combined, row)]
            arithmetic['large_formula_witness_coordinates'] += form.rank
        assert combined == [2 if j == offset + index else 0 for j in range(form.rank)]
        assert not form.contains_sparse(((group, index, 1),))
        assert form.contains_sparse(((group, index, 2),))
        witnesses.append(dict(group=group, index=index, coefficients=coefficients))
        offset += size
    large_controls.append(dict(cycles=cycles, width=form.width, period=form.period,
                               head_counts=form.head_counts, rank=form.rank, free_rank=form.free_rank,
                               torsion_rank=form.torsion_rank, torsion_order=form.torsion_order,
                               sparse_witnesses=witnesses, constructor_work=dict(form.work),
                               product_orbit_traversed=False, physical_states_expanded=False))

    axis = 3 * 10**100 - 1
    huge = OddCycleWaveContacts(((2, 5, axis),))
    coefficients = huge.torsion_witness(0, 0)
    cuts = (1, 2, 6, 7, 12, huge.width - 1, huge.width)
    for cut in cuts:
        actual = sum(value * huge.contact_coordinate(cut, time) for time, value in coefficients.items())
        assert actual == (2 if cut == 1 else 0)
    assert huge.contains_sparse(((0, 0, 2),), endpoint=-4)
    assert not huge.contains_sparse(((0, 0, 1),), endpoint=-4)
    symbolic = dict(axes=huge.axes, width=huge.width, period=huge.period,
                    rank=huge.rank, free_rank=huge.free_rank, torsion_order=huge.torsion_order,
                    witness=coefficients, checked_cuts=cuts, constructor_work=dict(huge.work),
                    product_orbit_traversed=False, physical_states_expanded=False,
                    reduced_arrays_expanded=False)

    here = Path(__file__).resolve().parent
    names = ('odd_cycle_wave_contacts.py', 'test_odd_cycle_wave_contacts.py',
             'odd_cycle_wave_audit.py', 'bounded_four_wave.py', 'bounded_three.py',
             'contact_lattice.py', 'contact_product_lattice_audit.py',
             'phase_contact_torsion_audit.py', 'scalar_counter.py', 'erasure_marginal_clock.py')
    return dict(result='Odd-cycle phase selections give contact torsion (Z/2)^k at occupancy cap four',
                components=components, full_products=full, structural_products=structural,
                large_products=large_controls, symbolic_product=symbolic,
                independent_scalar_work=dict(reference), independent_integer_work=dict(arithmetic),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in names},
                limitations=[
                    'All constructed products are silent and nonerodible; the erodible contact conjecture remains open.',
                    'No native even-sector promise is made for these cap-four products.',
                    'Unbounded torsion order and rank are proved; the torsion exponent in this family stays two.',
                    'Periods are supplied by the existing explicit wave theorem, not discovered canonically.',
                    'Construction work counts selected integer operations, not full bit costs or resident memory.',
                    'Only the two small products are traversed completely; larger witnesses use proved formulas and stated component checks.',
                    'Exploratory residue-subset searches are outside these reproducible audit totals.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/odd-cycle-wave-contacts.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print('Scalar checks:', result['independent_scalar_work'])
    for row in result['large_products']:
        print('Large:', row['width'], row['period'], row['rank'], row['torsion_order'])
