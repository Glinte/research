"""Independent scalar and rational certificates for synchronized torsion."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

from contact_lattice import ContactLattice
from local_score_obstruction import sector
from phase_contact_torsion import construct
from scalar_counter import _advance


def contacts(state, work):
    total, row = 0, []
    for k, value in enumerate(state, 1):
        total += value
        row.append(int(total == k))
        work['contact_coordinates'] += 1
    return tuple(row)


def rational_solve(matrix, target, work):
    """Return determinant and exact solution, using rational elimination."""
    n = len(matrix)
    a = [[Fraction(x) for x in row] + [Fraction(y)]
         for row, y in zip(matrix, target)]
    determinant = Fraction(1)
    for k in range(n):
        pivot = next(i for i in range(k, n) if a[i][k])
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            determinant = -determinant
        value = a[k][k]
        determinant *= value
        a[k] = [entry / value for entry in a[k]]
        work['rational_coordinates'] += n + 1
        for i in range(n):
            if i == k or not a[i][k]:
                continue
            value = a[i][k]
            a[i] = [x - value * y for x, y in zip(a[i], a[k])]
            work['rational_coordinates'] += n + 1
    assert determinant.denominator == 1
    return int(determinant), tuple(row[-1] for row in a)


def modular_rank(matrix, prime, work):
    a = [[x % prime for x in row] for row in matrix]
    rank = 0
    for k in range(len(a[0])):
        pivot = next((i for i in range(rank, len(a)) if a[i][k]), None)
        if pivot is None:
            continue
        a[rank], a[pivot] = a[pivot], a[rank]
        inverse = pow(a[rank][k], -1, prime)
        a[rank] = [(x * inverse) % prime for x in a[rank]]
        for i in range(len(a)):
            if i != rank and a[i][k]:
                value = a[i][k]
                a[i] = [(x - value * y) % prime for x, y in zip(a[i], a[rank])]
                work['modular_coordinates'] += len(a[0])
        rank += 1
    return rank


def audit():
    reference, construction = Counter(), Counter()
    certificates, products, symbolic = [], [], []

    def build(period, repeats=0):
        form = construct(period, repeats)
        construction.update(form.construction)
        construction['constructors'] += 1
        return form

    for period in (16, 18, 20):
        base = build(period)
        current, literal = list(base.cycle[0]), []
        for t in range(period):
            assert tuple(current) == base.cycle[t]
            assert current[-1] == 0 and sector(current) == t % 2
            row = contacts(current, reference)
            assert row == (int(current[0] == 1),) + (0,) * (base.block_width - 2) + (1,)
            literal.append(tuple(current))
            _advance(current)
            reference['component_sweeps'] += 1
            reference['component_gates'] += base.block_width - 1
        assert tuple(current) == base.cycle[0] and len(set(literal)) == period
        q, d = base.phase_blocks, base.torsion_order
        matrix = tuple(tuple(int(literal[(2 * (t + j)) % period][0] == 1)
                             for j in range(q)) for t in range(q))
        assert matrix == base.head_matrix()
        transpose = tuple(zip(*matrix))
        determinant, solution = rational_solve(transpose, (d,) + (0,) * (q - 1), reference)
        assert abs(determinant) == d and all(x.denominator == 1 for x in solution)
        coefficients = tuple(map(int, solution))
        assert all(sum(coefficients[t] * matrix[t][j] for t in range(q))
                   == (d if j == 0 else 0) for j in range(q))
        weights = base.congruence_weights()
        assert 1 in weights
        assert all(sum(a * b for a, b in zip(row, weights)) % d == 0 for row in matrix)
        lattice = ContactLattice(q)
        for row in matrix:
            lattice.add(sum(value << j for j, value in enumerate(row)))
        assert lattice.index == d
        ranks = {prime: modular_rank(matrix, prime, reference) for prime in (2, 3, 5, 7)}
        assert all(rank == q - int(d % prime == 0) for prime, rank in ranks.items())
        certificates.append(dict(period=period, root=literal[0], orbit=literal,
                                 component_width=base.block_width, maximum_occupancy=6,
                                 even_head_matrix=matrix, determinant=determinant,
                                 congruence_weights=weights, modulus=d,
                                 integer_basis=lattice.basis, lattice_work=lattice.work,
                                 modular_ranks=ranks, torsion_witness_even_coefficients=coefficients,
                                 torsion_witness_odd_coefficient=-sum(coefficients)))

        for repeats in (0, 1, 8, 64):
            form = build(period, repeats)
            source = form.state_at()
            current, rows = list(source), []
            reference['materialized_coordinates'] += form.width
            for t in range(period):
                assert tuple(current) == form.state_at(t)
                reference['endpoint_coordinates'] += form.width
                assert sector(current) == t % 2 and max(current) <= 6 and current[-1] == 0
                row = contacts(current, reference)
                for j in range(q + repeats):
                    phase = (t + 2 * j) % period if j < q else t
                    expected = (int(literal[phase][0] == 1),) + (0,) * (form.block_width - 2) + (1,)
                    assert row[j * form.block_width:(j + 1) * form.block_width] == expected
                rows.append(row)
                _advance(current)
                reference['product_sweeps'] += 1
                reference['product_gates'] += form.width - 1
                assert (tuple(current) == source) == (t == period - 1)
            # This is a full ambient integer combination of actual phases.
            combined = tuple(sum(coefficients[t] * rows[2 * t][k] for t in range(q))
                             - sum(coefficients) * rows[1][k] for k in range(form.width))
            support = (0,) + tuple(j * form.block_width for j in range(q, q + repeats))
            assert combined == tuple(d if k in support else 0 for k in range(form.width))
            reference['witness_coordinates'] += (q + 1) * form.width
            products.append(dict(period=period, repeats=repeats, width=form.width,
                                 rank=form.rank, free_quotient_rank=form.free_rank,
                                 cyclic_torsion_order=d, witnessed_multiple=d,
                                 witness_support=support))

        form = build(period, 10**100)
        queries = []
        for time in (0, 1, 10**100 + 7):
            for index in (0, form.block_width + 1, form.width - 2, form.width - 1):
                j, k = divmod(index, form.block_width)
                phase = (time + (2 * j if j < q else 0)) % period
                answer = form.coordinate(index, time)
                assert answer == literal[phase][k]
                queries.append(dict(time=time, index=index, value=answer))
                reference['symbolic_coordinate_queries'] += 1
        symbolic.append(dict(period=period, repeats=form.repeats, width=form.width,
                             rank=form.rank, free_quotient_rank=form.free_rank,
                             cyclic_torsion_order=form.torsion_order, queries=queries))

    here = Path(__file__).resolve().parent
    names = ('phase_contact_torsion.py', 'phase_contact_torsion_audit.py',
             'test_phase_contact_torsion.py', 'contact_lattice.py',
             'scalar_counter.py', 'snaperz.py', 'local_score_obstruction.py',
             'sixteen_section.py', 'erasure_marginal_clock.py')
    return dict(result='Native synchronized silent products have cyclic contact torsion 3, 4 and 8',
                finite_certificates=certificates, complete_product_controls=products,
                symbolic_width_controls=symbolic, constructor_work=dict(construction),
                independent_reference_work=dict(reference),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest() for name in names},
                scope=[
                    'Each finite component has a saturated rank-two lattice.',
                    'All product inputs are nonerodible; the erodible integer-contact conjecture remains open.',
                    'The primitive period stays 16, 18 or 20 as repetitions increase.',
                    'These three fixed torsion orders do not establish unbounded torsion order.',
                    'Constructor and reference ledgers are selected work, not complete bit complexity.',
                    'No subexponential canonical counter or general counting lower bound follows.'])


if __name__ == '__main__':
    result = audit()
    (Path(__file__).resolve().parent / 'results/phase-contact-torsion.json').write_text(
        json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: result[k] for k in ('result', 'constructor_work', 'independent_reference_work')}, indent=2))
