"""Independent scalar audit of compressed completion queries and their scope."""

from collections import Counter
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

from particle_contact_transfer import ParticleGraph, particle_graph
from particle_pump_completion import ParticlePump
from period21_erodible import certificate
from scalar_counter import _advance


def advance(state, work, kind):
    work[kind + '_sweeps'] += 1
    work[kind + '_gates'] += len(state) - 1
    _advance(state)


def scalar_orbit(source, work, cap=1000000):
    current, result = list(source), []
    while not result or tuple(current) != source:
        if len(result) == cap:
            raise RuntimeError('independent orbit cap')
        result.append(tuple(current))
        advance(current, work, 'ordinary')
    return result


def scalar_erasure(source, work, cap=1000000):
    current, elapsed = list(source), 0
    while current:
        if elapsed == cap:
            raise RuntimeError('independent erasure cap')
        advance(current, work, 'erasure')
        elapsed += 1
        if current[-1]:
            assert current[-1] == 1
            current.pop()
    return elapsed


def audit():
    data, work = certificate(), Counter()
    pump = ParticlePump(data['head'], data['block'])
    examples, query_work = [], Counter()
    head_contacts = [sum(h[t] == 1 for h, _ in data['head']) for t in range(21)]
    block_contacts = [sum(h[t] == 1 for h, _ in data['block']) for t in range(21)]
    for k in (0, 1, 2, 3, 10):
        source = pump.materialize(pump.point(k))
        orbit = scalar_orbit(source, work)
        assert len(orbit) == 21
        balanced = []
        for phase, state in enumerate(orbit):
            point = pump.point(k, phase)
            assert pump.materialize(point) == state
            assert tuple(pump.coordinate(point, i) for i in range(len(state))) == state
            result = pump.completion(point)
            elapsed = scalar_erasure(state, work)
            assert result['elapsed'] == elapsed
            current, marker, visits = list(state), len(state), 0
            for step in range(elapsed):
                advance(current, work, 'completion')
                visits += current[-1]
                marker -= int(current[marker - 1] > 0)
                assert marker > 0 or step + 1 == elapsed
            assert marker == 0
            assert pump.materialize(result['endpoint']) == tuple(current) == orbit[16]
            assert result['terminal_visits'] == visits
            assert result['terminal_parity'] == visits % 2
            query_work.update(result['work'])
            total, count = 0, 0
            for i, value in enumerate(state, 1):
                total += value
                count += int(total == i)
            balanced.append(count)
            assert count == head_contacts[phase] + k * block_contacts[phase]
        fixed = pump.completion(pump.point(k, 16))
        assert fixed['endpoint'] == pump.point(k, 16)
        assert fixed['elapsed'] == 21 * (3 * k + 2)
        assert fixed['terminal_visits'] == 6 * (3 * k + 2)
        assert min(balanced) == (2 if not k else 3 * k + 3)
        examples.append(dict(k=k, width=len(source), ordinary_period=21,
                             completion_cycle_steps=1, winding=3 * k + 2,
                             minimum_balanced_prefixes=min(balanced),
                             fixed_completion_clock=fixed['elapsed'],
                             fixed_terminal_visits=fixed['terminal_visits']))

    canonical = []
    for n in range(1, 21):
        orbit = scalar_orbit((n,) + (0,) * (n - 1), work)
        minima, maxima = [n] * n, [0] * n
        for state in orbit:
            particle = 0
            for position, mass in enumerate(state):
                for _ in range(mass):
                    h = particle + 1 - position
                    minima[particle] = min(minima[particle], h)
                    maxima[particle] = max(maxima[particle], h)
                    particle += 1
                    work['canonical_particle_coordinates'] += 1
        assert minima == [1] * n and maxima == list(range(1, n + 1))
        canonical.append(dict(width=n, period=len(orbit),
                              height_amplitudes=[b - a for a, b in zip(minima, maxima)]))

    alias_sources = ((1, 1, 2, 0, 2, 1, 0, 1, 1), (1, 1, 2, 0, 1, 3, 0, 0, 1))
    aliases, orbits = [], []
    for source in alias_sources:
        orbit = scalar_orbit(source, work)
        assert len(orbit) == 35
        clocks = [scalar_erasure(state, work) for state in orbit]
        assert clocks == [25 - t + 35 * (t >= 14) for t in range(35)]
        aliases.append(dict(source=source, period=35, clocks=clocks,
                            terminal_visits=sum(state[-1] for state in orbit)))
        orbits.append(set(orbit))
    assert orbits[0].isdisjoint(orbits[1])

    probes = []
    for p in (22, 25):
        graph = particle_graph(p, max_frontiers=300000, max_work=60000000)
        assert isinstance(graph, ParticleGraph), graph
        result = graph.all_width_summary()
        assert result['status'] == 'finite_polynomial'
        probes.append(result)

    huge = pump.completion(pump.point(10**100, 16))
    huge['endpoint'] = asdict(huge['endpoint'])
    here = Path(__file__).resolve().parent
    sources = ('particle_pump_completion.py', 'particle_pump_audit.py',
               'test_particle_pump_completion.py', 'particle_contact_transfer.py',
               'periodic_contact_transfer.py', 'root_terminal_observation.py',
               'controlled_peak.py', 'period21_erodible.py', 'scalar_counter.py',
               'results/period21-particle-pump.json')
    return dict(status='verified', source_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                                                for name in sources},
                compilation_work=pump.work, completion_query_work=dict(query_work),
                independent_work=dict(work), examples=examples,
                head_contact_counts=head_contacts, block_contact_counts=block_contacts,
                huge_parameter_query=huge, canonical_controls=canonical,
                clock_profile_aliases=aliases, bounded_period_probes=probes,
                limitations=['certificate discovery is not free',
                             'no repeated frontier on a canonical full-period history',
                             'no general successful-component classification established'])


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).with_name('results') / 'particle-pump-completion.json'
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in
                     ('status', 'compilation_work', 'independent_work', 'clock_profile_aliases')}))
