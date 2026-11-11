"""All-width contact quotients on the complete period-21 normal form."""

from collections import Counter, deque
from hashlib import sha256
import json
from pathlib import Path

from contact_lattice import contact_row
from contact_smith import determinant, smith, verify
from particle_contact_transfer import Ledger, ParticleGraph, next_profiles, normalize, particle_graph
from particle_pump_audit import scalar_erasure, scalar_orbit
from period21_normal_form import Catalogue, build_certificate, rotate


def contact_matrix(profiles):
    """Physical cut order 1,...,n: H_2,...,H_n,H_1, where H_1=1."""
    if not profiles:
        return []
    columns = profiles[1:] + profiles[:1]
    return [[int(h[t] == 1) for h, _ in columns] for t in range(len(columns[0][0]))]


def finite_histories(graph, max_paths=100000, work=None):
    """Enumerate every accepted raw history of an acyclic successful graph.

    Includes actual temporal phase choices behind quotient edge weights.
    A cap raises; it never supplies a complete-domain conclusion.
    """
    summary = graph.all_width_summary()
    if summary['status'] != 'finite_polynomial':
        raise ValueError('finite accepted support required')
    if work is None:
        work = Counter()
    reverse = [[] for _ in graph.rows]
    for i, row in enumerate(graph.rows):
        for j, _ in row:
            reverse[j].append(i)
    good, pending = set(graph.accepting), deque(graph.accepting)
    while pending:
        for i in reverse[pending.popleft()]:
            if i not in good:
                good.add(i)
                pending.append(i)
    indices = {graph.frontiers[i]: i for i in good}
    ledger, edges = Ledger(10000000), {}
    for i in sorted(good):
        row = []
        for raw in next_profiles(graph.frontiers[i], ledger):
            child, shift = normalize(raw)
            ledger.charge('rotation_profile_coordinates', graph.period)
            if child in indices:
                row.append((indices[child], shift))
        assert Counter(j for j, _ in row) == {j: m for j, m in graph.rows[i] if j in good}
        edges[i] = row
    for name, amount in ledger.work.items():
        work['phase_recovery_' + name] += amount
    pending, walked = [(0, 0, (graph.frontiers[0],))], 0
    while pending:
        if walked == max_paths:
            raise RuntimeError('finite history path cap')
        walked += 1
        work['path_nodes'] += 1
        vertex, offset, profiles = pending.pop()
        if vertex in graph.accepting:
            yield profiles
        for child, shift in edges[vertex]:
            following = (offset - shift) % graph.period
            pending.append((child, following, profiles + (rotate(graph.frontiers[child], following),)))


def decode(profiles):
    state = [0] * len(profiles)
    for i, (h, _) in enumerate(profiles, 1):
        state[i - h[0]] += 1
    return tuple(state)


def check_physical(profiles, work):
    source = decode(profiles)
    orbit = scalar_orbit(source, work, cap=len(profiles[0][0]) + 1)
    assert len(profiles[0][0]) % len(orbit) == 0
    matrix = contact_matrix(profiles)
    for t, row in enumerate(matrix):
        work['independent_contact_coordinates'] += len(source)
        assert contact_row(orbit[t % len(orbit)]) == sum(bit << k for k, bit in enumerate(row))
    scalar_erasure(source, work, cap=len(profiles) * len(matrix) + 1)
    return matrix, orbit


def audit():
    work, integer_work, short = Counter(), Counter(), []

    def add_integer_work(certificate):
        for name, value in certificate['work'].items():
            if name == 'peak_integer_bits':
                integer_work[name] = max(integer_work[name], value)
            else:
                integer_work[name] += value
    # Fresh all-width verification at every smaller temporal period.
    for period in range(1, 21):
        graph = particle_graph(period)
        if not isinstance(graph, ParticleGraph):
            raise RuntimeError(f'incomplete period {period}: {graph}')
        states, counts, construction_work = set(), Counter(), Counter()
        for profiles in finite_histories(graph, work=construction_work):
            matrix, _ = check_physical(profiles, work)
            source = decode(profiles)
            assert source not in states
            states.add(source)
            counts[len(source)] += 1
            certificate = smith(matrix)
            assert verify(matrix, certificate)
            assert certificate['rank'] == len(source) and certificate['torsion'] == []
            add_integer_work(certificate)
        maximum = max(map(len, states))
        assert [1] + [counts[n] for n in range(1, maximum + 2)] == graph.counts(maximum + 1)
        short.append(dict(period_divisor=period, states=len(states), maximum_width=maximum,
                          graph_work=graph.work, history_work=dict(construction_work)))

    graph = particle_graph(21)
    if not isinstance(graph, ParticleGraph):
        raise RuntimeError(f'incomplete period 21: {graph}')
    data, construction = build_certificate(graph)
    here = Path(__file__).resolve().parent
    stored = json.loads((here / 'results/period21-normal-form-certificate.json').read_text())
    assert json.loads(json.dumps(data)) == stored
    cat = Catalogue(data)
    records, witnesses = [], []
    words = [('finite', i, profiles) for i, profiles in enumerate(cat.finite_profiles)]
    words += [('pump', i, pump.head + pump.tail) for i, pump in enumerate(cat.pumps)]
    for kind, index, profiles in words:
        matrix, orbit = check_physical(profiles, work)
        certificate = smith(matrix)
        assert verify(matrix, certificate)
        add_integer_work(certificate)
        record = dict(kind=kind, index=index, width=len(profiles), period=len(orbit),
                      rank=certificate['rank'], free_rank=certificate['free_rank'],
                      torsion=certificate['torsion'])
        records.append(record)
        if certificate['torsion']:
            congruences = []
            for j, modulus in enumerate(certificate['diagonal']):
                if modulus > 1:
                    coefficients = [row[j] % modulus for row in certificate['right']]
                    assert all(sum(a * b for a, b in zip(row, coefficients)) % modulus == 0 for row in matrix)
                    congruences.append(dict(modulus=modulus, coefficients=coefficients))
            witness = {**record, 'source': orbit[0], 'congruences': congruences,
                       'erasure_clock': scalar_erasure(orbit[0], work)}
            # Keep complete unimodular certificates for three concise controls.
            if (kind, index) in (('pump', 90), ('finite', 1), ('finite', 65)):
                witness['matrix'] = matrix
                witness['smith_certificate'] = certificate
            witnesses.append(witness)

    assert len(witnesses) == 10
    assert Counter(tuple(w['torsion']) for w in witnesses) == {(2,): 8, (8,): 1, (20,): 1}
    assert min(w['width'] for w in witnesses) == 17 and max(w['width'] for w in witnesses) == 29
    singular = [r for r in records if r['rank'] < min(r['width'], 21)]
    assert singular == [dict(kind='finite', index=44, width=21, period=21, rank=20, free_rank=1, torsion=[]),
                        dict(kind='pump', index=77, width=23, period=21, rank=20, free_rank=3, torsion=[])]

    # One common integral basis proves all k>=1, with no large-width matrix.
    prefix = (cat.head + cat.block)[:23]
    indices = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 21, 22)
    minor = [[int(prefix[j][0][t] == 1) for j in indices] for t in range(21)]
    assert determinant(minor) == 1
    for pump in cat.pumps:
        assert (pump.head + pump.block)[:23] == prefix
        for k in (1, 2):
            profiles = pump.head + pump.block * k + pump.tail
            matrix, _ = check_physical(profiles, work)
            certificate = smith(matrix)
            assert verify(matrix, certificate)
            assert certificate['rank'] == 21 and certificate['torsion'] == []
            add_integer_work(certificate)

    sample = next(w for w in witnesses if w['kind'] == 'pump' and w['index'] == 90)
    support = [i + 1 for i, value in enumerate(sample['congruences'][0]['coefficients']) if value]
    assert support == [2, 6, 9, 16, 17]
    large_width = 14 + 21 * 10**100
    return dict(status='verified', smaller_periods=short, period21_construction=construction,
                finite_and_seed_quotients=records, torsion_witnesses=witnesses,
                rank_exceptions=[{**row, 'source': cat.materialize(cat.point(row['kind'], row['index']))}
                                 for row in singular],
                common_unit_minor=dict(particle_indices=[i + 1 for i in indices],
                                       physical_cuts=['n' if not i else i for i in indices],
                                       matrix=minor, determinant=1),
                huge_query=dict(width=large_width, rank=21, free_rank=large_width - 21, torsion=[]),
                integer_work=dict(integer_work), independent_work=dict(work),
                conclusions=dict(minimum_temporal_period_for_erodible_torsion=21,
                                 period21_torsion_cycles=10, period21_torsion_max_width=29,
                                 saturated_for_every_period21_width_at_least=30),
                limitations=['minimum width 17 is only within period 21',
                             'contact congruences are orbit-specific, not global invariants',
                             'no canonical-period algorithm or general lower bound'])


if __name__ == '__main__':
    result = audit()
    here = Path(__file__).resolve().parent
    names = ('contact_smith.py', 'test_contact_smith.py', 'period21_contact_torsion.py',
             'test_period21_contact_torsion.py', 'period21_normal_form.py',
             'single_loop_transfer.py', 'particle_contact_transfer.py',
             'periodic_contact_transfer.py', 'root_terminal_observation.py',
             'controlled_peak.py', 'particle_pump_completion.py', 'particle_pump_audit.py',
             'contact_lattice.py', 'scalar_counter.py', 'results/period21-normal-form-certificate.json')
    result['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in names}
    (here / 'results/period21-contact-torsion.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in ('status', 'conclusions', 'independent_work')}))
