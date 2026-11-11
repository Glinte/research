"""Rebuild the complete graph and audit the all-width period-21 catalogue."""

from collections import Counter
from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

from particle_contact_transfer import ParticleGraph, particle_graph
from particle_pump_audit import scalar_erasure, scalar_orbit, advance
from period21_normal_form import Catalogue, build_certificate
from single_loop_transfer import feedback_series


def audit():
    graph = particle_graph(21)
    if not isinstance(graph, ParticleGraph):
        raise RuntimeError(f'incomplete graph: {graph}')
    data, evidence = build_certificate(graph)
    cat = Catalogue(data)
    series = feedback_series(graph)
    assert (len(cat.head), len(cat.block), len(cat.tails), len(cat.finite_paths)) == (10, 21, 92, 67)
    assert max(map(len, cat.finite_paths)) == 38
    assert min(map(len, cat.tails)) == 4 and max(map(len, cat.tails)) == 49
    assert (cat.reset_phase, cat.loop_clock, cat.head_clock) == (8, 63, 26)
    first = cat.pumps[0]
    assert first.block_successor == (8,) * 21
    assert first.block_delays == tuple(71 - t + 21 * (t >= 10) for t in range(21))
    assert first.head_clocks == tuple(34 - t + 21 * (t >= 10) for t in range(21))
    assert all(pump.tail_successor == (8,) * 21 for pump in cat.pumps)
    finite_images = Counter()
    reset_prefixes = {}

    def contact_image(profiles):
        image = list(range(21))
        for height, _ in reversed(profiles):
            image = [(t + next(d for d in range(1, 22) if height[(t + d) % 21] == 1)) % 21
                     for t in image]
        return set(image)

    for i, path in enumerate(cat.finite_paths):
        if len(path) > 1:
            image = tuple(sorted({cat.completion(cat.point('finite', i, 0, t))['endpoint'].phase
                                  for t in range(21)}))
            finite_images[image] += 1
            profiles = cat.finite_profiles[i]
            length = next(m for m in range(1, len(path) + 1)
                          if len(contact_image(profiles[:m])) == 1)
            reset_prefixes[path[:length]] = image[0]
    assert finite_images == {(8,): 33, (13,): 33}
    assert len(reset_prefixes) == 3
    assert sorted((len(path), phase) for path, phase in reset_prefixes.items()) == [(7, 13), (9, 8), (9, 8)]
    assert cat.head_path[:7] in reset_prefixes
    assert [len(contact_image(cat.head[:m])) for m in range(1, 8)] == [21, 8, 4, 3, 3, 2, 1]
    assert contact_image(cat.block[:4]) == {8}
    winding_counts = Counter(cat.completion(cat.point('pump', i, 0, 13))['elapsed'] // 21
                             for i in range(92))
    # Every nontrivial successful path crosses the one 21-way phase edge.
    phase_source, phase_target, _ = data['global_phase_edge']
    assert phase_source == 0 and cat.head_path[:2] == (0, phase_target)
    assert all(len(path) == 1 or path[:2] == (0, phase_target) for path in cat.finite_paths)
    h = cat.frontiers[phase_target][0]
    assert all(any(h[t] != h[(t + shift) % 21] for t in range(21)) for shift in (1, 3, 7))

    # Compare the rational series with weighted paths in the full graph.
    counts = graph.counts(140)
    assert counts == series.coefficients(140) == [cat.count(n) for n in range(141)]
    assert len(series.numerator()) - 1 == 55
    assert all(counts[n] == counts[n + 21] for n in range(35, 120))
    assert (counts[34], counts[55]) == (126, 84)
    residues = [cat.count(42 + r) // 21 for r in range(21)]
    assert residues == [2, 4, 6, 6, 2, 3, 3, 10, 9, 5, 7, 3, 8, 4, 2, 3, 3, 7, 2, 3, 0]
    assert sum(residues) == 92 and max(counts) == 252 and counts.index(252) == 29

    work, query_work = Counter(), Counter()
    completion_points = [cat.point('empty')]
    completion_points += [cat.point('finite', i) for i in range(len(cat.finite_paths))]
    completion_points += [cat.point('pump', i, k) for i in range(92) for k in (0, 1, 2)]
    completion_queries = 0
    for point in completion_points:
        source = cat.materialize(point)
        orbit = scalar_orbit(source, work) if source else [()]
        assert len(orbit) == (21 if len(source) > 1 else 1)
        for phase, state in enumerate(orbit):
            actual = cat.point(point.kind, point.index, point.repetitions, phase)
            assert cat.materialize(actual) == state
            result = cat.completion(actual)
            elapsed = scalar_erasure(state, work, cap=21 * len(state) + 1)
            assert result['elapsed'] == elapsed
            current, marker, visits = list(state), len(state), 0
            for tick in range(elapsed):
                advance(current, work, 'completion')
                visits += current[-1]
                marker -= int(current[marker - 1] > 0)
                assert marker > 0 or tick + 1 == elapsed
            assert marker == 0
            assert cat.materialize(result['endpoint']) == tuple(current)
            assert result['terminal_visits'] == visits and result['terminal_parity'] == visits % 2
            query_work.update(result['work'])
            completion_queries += 1

    # Independent scalar cycles ensure phases and distinct normal forms do
    # not overlap at any checked width. All-width uniqueness is by paths.
    decoded_states, decoded_cycles = 0, 0
    for width in range(141):
        states = set()
        for point in cat.at_width(width):
            source = cat.materialize(point)
            assert tuple(cat.coordinate(point, i) for i in range(width)) == source
            orbit = scalar_orbit(source, work) if width else [()]
            assert states.isdisjoint(orbit)
            states.update(orbit)
            decoded_cycles += 1
        assert len(states) == counts[width]
        ranked = {cat.materialize(cat.unrank(width, rank)) for rank in range(counts[width])}
        assert ranked == states
        decoded_states += len(states)

    huge_width = 14 + 21 * 10**100
    huge = []
    for rank in range(cat.count(huge_width)):
        point = cat.unrank(huge_width, rank)
        result = cat.completion(point)
        assert result['work']['affine_clock_terms'] == 3
        assert cat.width(result['endpoint']) == huge_width
        if rank == 0:
            huge.append(dict(width=huge_width, count=cat.count(huge_width), rank=rank,
                             point=asdict(point), endpoint=asdict(result['endpoint']),
                             elapsed=result['elapsed'], terminal_visits=result['terminal_visits'],
                             terminal_parity=result['terminal_parity'], work=result['work'],
                             first_ten=[cat.coordinate(point, i) for i in range(10)],
                             last_ten=[cat.coordinate(point, huge_width - 10 + i) for i in range(10)]))
    assert cat.count(huge_width) == 42

    return data, dict(status='verified', construction=evidence,
                     pump_compilation_work=dict(cat.compilation_work),
                     finite_primitive_cycles=66, unbounded_families=92,
                     finite_max_width=38, pump_seed_width_range=[14, 59],
                     completion_reset_phase=8, loop_erasure_clock=63, head_erasure_clock=26,
                     loop_phase_map=list(first.block_successor), loop_clock=list(first.block_delays),
                     head_clock=list(first.head_clocks),
                     finite_completion_images=[dict(phase=image[0], cycles=number)
                                               for image, number in sorted(finite_images.items())],
                     synchronizing_prefixes=[dict(path=path, completion_phase=phase)
                                             for path, phase in sorted(reset_prefixes.items())],
                     common_head_prefix_image_sizes=[21, 8, 4, 3, 3, 2, 1],
                     pump_base_winding_counts=dict(sorted(winding_counts.items())),
                     counts_through_width_140=counts,
                     eventual_cycle_counts_by_width_mod_21=residues,
                     periodic_from_width=35, last_failure=[34, 126, 55, 84],
                     maximum_state_count=252, first_maximum_width=29,
                     completion_queries=completion_queries, completion_repetitions=[0, 1, 2],
                     decoded_states=decoded_states, decoded_cycles=decoded_cycles,
                     independent_work=dict(work), completion_query_work=dict(query_work),
                     huge_queries_checked=cat.count(huge_width), huge_example=huge[0],
                     limitations=['fixed temporal period 21',
                                  'certificate compilation is charged separately',
                                  'explicit decoding is linear in width',
                                  'no canonical-period construction or subexponential counter'])


if __name__ == '__main__':
    data, report = audit()
    here = Path(__file__).resolve().parent
    certificate_path = here / 'results/period21-normal-form-certificate.json'
    # Compact arrays keep the structural certificate reviewable in size.
    certificate_path.write_text(json.dumps(data, separators=(',', ':')) + '\n')
    sources = ('period21_normal_form.py', 'period21_normal_form_audit.py',
               'test_period21_normal_form.py', 'single_loop_transfer.py',
               'test_single_loop_transfer.py', 'particle_contact_transfer.py',
               'periodic_contact_transfer.py', 'root_terminal_observation.py',
               'controlled_peak.py', 'particle_pump_completion.py',
               'particle_pump_audit.py', 'scalar_counter.py',
               'results/period21-normal-form-certificate.json')
    report['source_sha256'] = {name: sha256((here / name).read_bytes()).hexdigest() for name in sources}
    path = here / 'results/period21-normal-form.json'
    path.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in
                     ('status', 'construction', 'completion_queries', 'decoded_states', 'independent_work')}))
