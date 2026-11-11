"""Fresh cross-representation and scalar checks of particle contact counting."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from contact_lattice import ContactLattice, contact_row
from controlled_peak import occupancies
from particle_contact_transfer import (Ledger, ParticleGraph, next_profiles,
                                       normalize, particle_graph)
from period21_erodible import (erasure_clock, family, history, verify_certificate,
                              verify_erasure_reduction)
from periodic_contact_transfer import ContactGraph, contact_graph
from scalar_counter import _advance
from snaperz import states


def advance(state, work, kind='ordinary'):
    work[kind + '_sweeps'] += 1
    work[kind + '_gates'] += max(0, len(state) - 1)
    result = list(state)
    _advance(result)
    return tuple(result)


def erasure(source, work):
    state, seen, elapsed = source, set(), 0
    while state and state not in seen:
        if elapsed == 1000000:
            raise RuntimeError('independent erasure budget reached')
        seen.add(state)
        state = advance(state, work, 'erasure')
        elapsed += 1
        if state[-1]:
            assert state[-1] == 1
            state = state[:-1]
    return dict(core=len(state), elapsed=elapsed)


def literal_counts(max_width, max_period, work):
    counts = {p: [1] + [0] * max_width for p in range(1, max_period + 1)}
    cycles = 0
    for n in range(1, max_width + 1):
        seen = set()
        for source in states(n):
            if source in seen:
                continue
            state, size = source, 0
            while not size or state != source:
                assert state not in seen
                seen.add(state)
                state = advance(state, work)
                size += 1
            cycles += 1
            if erasure(source, work)['core'] == 0:
                for p in range(size, max_period + 1, size):
                    counts[p][n] += size
    return counts, cycles


def accepted_history(graph, width):
    """Reconstruct one counted path, paying for its DP and phase transport."""
    parents = [{0: None}]
    edge_checks = 0
    for _ in range(width - 1):
        following = {}
        for source in parents[-1]:
            for target, _ in graph.rows[source]:
                edge_checks += 1
                following.setdefault(target, source)
        parents.append(following)
    node = min(set(parents[-1]) & graph.accepting)
    path = [node]
    for layer in reversed(parents[1:]):
        node = layer[node]
        path.append(node)
    path.reverse()
    ledger = Ledger(100000000)
    offset, heights = 0, [graph.frontiers[0][0]]
    for source, target in zip(path, path[1:]):
        for raw in next_profiles(graph.frontiers[source], ledger):
            normalized, shift = normalize(raw)
            ledger.charge('rotation_profile_coordinates', graph.period)
            if normalized == graph.frontiers[target]:
                offset = (offset - shift) % graph.period
                h = normalized[0]
                heights.append(h[offset:] + h[:offset])
                break
        else:
            raise AssertionError('missing quotient edge')
    result = tuple(occupancies(tuple(i + 1 - h[t] for i, h in enumerate(heights)))
                   for t in range(graph.period))
    return result, dict(edge_checks=edge_checks, **ledger.work)


def audit():
    work = Counter()
    expected, cycles = literal_counts(10, 21, work)
    summaries, old_work = [], Counter()
    for p in range(1, 22):
        graph = particle_graph(p)
        assert isinstance(graph, ParticleGraph), graph
        assert graph.counts(10) == expected[p]
        summary = graph.all_width_summary()
        if p <= 20:
            old = contact_graph(p, max_nodes=20000000)
            assert isinstance(old, ContactGraph), old
            old_summary = old.all_width_summary()
            assert summary['coefficients'] == old_summary['coefficients']
            assert summary['maximum_width'] <= p
            old_work.update(old.work)
        else:
            assert summary['status'] == 'infinitely_many_widths'
            summary['counts_through_100'] = graph.counts(100)
            small_history, witness_work = accepted_history(graph, 22)
        summaries.append(summary)

    pump_checks = []
    for k in (0, 1, 2, 3, 10):
        phases = history(k)
        source = family(k)
        assert source == phases[0] and len(set(phases)) == 21
        state, union = source, 0
        for phase in phases:
            assert phase == state
            union |= contact_row(state)
            state = advance(state, work)
        assert state == source and union == (1 << len(source)) - 1
        result = erasure(source, work)
        assert result['core'] == 0
        assert result['elapsed'] == erasure_clock(k)
        pump_checks.append(dict(repetitions=k, width=len(source), period=21,
                                terminal_visits=sum(x[-1] for x in phases), **result))
    lattice = ContactLattice(35)
    for phase in history(1):
        lattice.add(contact_row(phase))
    assert lattice.rank == 21

    state, union = small_history[0], 0
    assert len(set(small_history)) == 21
    small_lattice = ContactLattice(22)
    for phase in small_history:
        assert state == phase
        union |= contact_row(state)
        small_lattice.add(contact_row(state))
        state = advance(state, work)
    assert state == small_history[0] and union == (1 << 22) - 1
    small_erasure = erasure(state, work)
    assert small_erasure['core'] == 0
    here = Path(__file__).resolve().parent
    sources = ('particle_contact_transfer.py', 'particle_contact_audit.py',
               'period21_erodible.py', 'controlled_peak.py',
               'periodic_contact_transfer.py', 'root_terminal_observation.py',
               'contact_lattice.py', 'snaperz.py', 'scalar_counter.py',
               'results/period21-particle-pump.json')
    return dict(status='verified', finite_certificate=verify_certificate(),
                erasure_reduction=verify_erasure_reduction(),
                source_sha256={name: sha256((here / name).read_bytes()).hexdigest()
                               for name in sources},
                fresh_literal_width=10, fresh_literal_cycles=cycles,
                literal_counts=expected, independent_work=dict(work),
                fresh_cell_transfer_work=dict(old_work), periods=summaries,
                family_checks=pump_checks, width35_contact_rank=lattice.rank,
                smallest_width_counterexample=dict(source=small_history[0],
                    period=21, width=22, rank=small_lattice.rank,
                    erasure=small_erasure, construction_work=witness_work),
                limitations=['supplied temporal period, not a canonical-period algorithm',
                             'partial transfer graphs never certify counts',
                             'no asserted suspension or canonical-feature compatibility'])


if __name__ == '__main__':
    result = audit()
    path = Path(__file__).with_name('results') / 'particle-contact-transfer.json'
    path.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({key: result[key] for key in
                      ('status', 'fresh_literal_cycles', 'independent_work',
                       'smallest_width_counterexample')}))
