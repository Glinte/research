"""A complete finite catalogue for erodible states fixed by 21 sweeps.

The builder requires a completed particle graph. Its certificate contains
the successful frontiers, actual temporal edge offsets, every cut-free
path, and every possible exit after the common 21-particle loop. Loading
the certificate compiles queries; completeness is audited by rebuilding
the full graph, not inferred from the retained subgraph alone.
"""

from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path

from particle_contact_transfer import Ledger, ParticleGraph, next_profiles, normalize
from particle_pump_completion import ParticlePump, PumpLimit, natural
from single_loop_transfer import feedback_series


def rotate(frontier, offset):
    return tuple(values[offset:] + values[:offset] for values in frontier)


def build_certificate(graph):
    if not isinstance(graph, ParticleGraph) or graph.period != 21 or not graph.rotation_quotient:
        raise ValueError('completed rotation-quotient period-21 graph required')
    series = feedback_series(graph)
    source, target, weight = series.cut
    if weight != 1 or series.unit_loop_length() != 21:
        raise ValueError('expected one unit 21-edge return')
    heads = series.paths(0, {source})
    loops = series.paths(target, {source})
    if len(heads) != 1 or len(loops) != 1:
        raise ValueError('expected a unique head and loop')
    finite = series.paths(0, series.accepting)
    tails = series.paths(target, series.accepting)
    good = set(series.vertices)
    indices = {graph.frontiers[i]: i for i in good}
    ledger = Ledger(10000000)
    edges, weighted = [], []
    for i in series.vertices:
        children = {}
        for raw in next_profiles(graph.frontiers[i], ledger):
            normalized, shift = normalize(raw)
            ledger.charge('rotation_profile_coordinates', 21)
            if normalized in indices:
                children.setdefault(indices[normalized], []).append(shift)
        expected = {j: m for j, m in graph.rows[i] if j in good}
        if {j: len(shifts) for j, shifts in children.items()} != expected:
            raise AssertionError('raw temporal edge multiplicities disagree')
        for j, shifts in sorted(children.items()):
            if len(shifts) == 1:
                shift = shifts[0]
            elif i == 0 and sorted(shifts) == list(range(21)):
                # Choose one global time origin per ordinary cycle.
                shift = 0
                weighted.append((i, j, 21))
            else:
                raise ValueError('additional phase branching needs a different catalogue')
            edges.append((i, j, shift))
    if len(weighted) != 1:
        raise ValueError('expected exactly one global phase-choice edge')
    data = dict(period=21, frontiers=[(i, graph.frontiers[i]) for i in series.vertices],
                edges=edges, cut=series.cut, head=heads[0], loop=loops[0],
                finite_paths=finite, tails=tails, finite=series.finite, pump=series.pump,
                numerator=series.numerator(), global_phase_edge=weighted[0])
    evidence = dict(full_frontiers=len(graph.frontiers), full_edges=sum(map(len, graph.rows)),
                    successful_frontiers=len(good), successful_edges=len(edges),
                    graph_work=graph.work, series_work=series.work,
                    phase_transport_work=dict(ledger.work))
    return data, evidence


@dataclass(frozen=True)
class NormalPoint:
    kind: str
    index: int = 0
    repetitions: int = 0
    phase: int = 0


class Catalogue:
    def __init__(self, data):
        if data['period'] != 21:
            raise ValueError('period 21 required')
        self.data = data
        self.frontiers = {i: (tuple(h), tuple(q)) for i, (h, q) in data['frontiers']}
        self.shifts = {(i, j): shift for i, j, shift in data['edges']}
        self.finite_paths = tuple(map(tuple, data['finite_paths']))
        self.tails = tuple(map(tuple, data['tails']))
        self.head_path = tuple(data['head'])
        self.loop_path = tuple(data['loop'])
        self.finite_profiles = tuple(self._transport(path)[0] for path in self.finite_paths)
        self.head, offset = self._transport(self.head_path)
        self.block, after = self._transport(self.loop_path, self.head_path[-1], offset)
        if after != offset or self.head[-1] != self.block[-1] or len(self.block) != 21:
            raise ValueError('loop has not closed with zero phase shift')
        self.pumps = tuple(ParticlePump(self.head, self.block,
                                       tail=self._transport(path, self.head_path[-1], offset)[0])
                           for path in self.tails)
        tail_images = {phase for pump in self.pumps for phase in pump.tail_successor}
        if len(tail_images) != 1:
            raise ValueError('the common tail-reset phase was lost')
        self.reset_phase = tail_images.pop()
        first = self.pumps[0]
        if first.block_successor[self.reset_phase] != self.reset_phase:
            raise ValueError('the loop does not preserve the tail-reset phase')
        self.loop_clock = first.block_delays[self.reset_phase]
        self.head_clock = first.head_clocks[self.reset_phase]
        self.compilation_work = Counter()
        for pump in self.pumps:
            self.compilation_work.update(pump.work)

    def _transport(self, path, previous=None, offset=0):
        result = []
        for vertex in path:
            if previous is not None:
                offset = (offset - self.shifts[previous, vertex]) % 21
            result.append(rotate(self.frontiers[vertex], offset))
            previous = vertex
        return tuple(result), offset

    def point(self, kind, index=0, repetitions=0, phase=0):
        natural(index, 'index')
        natural(repetitions, 'repetitions')
        if type(phase) is not int:
            raise ValueError('integer phase required')
        if kind == 'empty':
            if index or repetitions:
                raise ValueError('invalid empty point')
            phase = 0
        elif kind == 'finite':
            if index >= len(self.finite_paths) or repetitions:
                raise ValueError('invalid finite point')
            phase %= 1 if len(self.finite_paths[index]) == 1 else 21
        elif kind == 'pump':
            if index >= len(self.pumps):
                raise ValueError('invalid pump index')
            phase %= 21
        else:
            raise ValueError('unknown point kind')
        return NormalPoint(kind, index, repetitions, phase)

    def width(self, point):
        point = self.point(**vars(point))
        if point.kind == 'empty':
            return 0
        if point.kind == 'finite':
            return len(self.finite_paths[point.index])
        return len(self.head) + 21 * point.repetitions + len(self.tails[point.index])

    def at_width(self, width):
        """One compressed representative per ordinary cycle, in catalogue order."""
        natural(width, 'width')
        if width == 0:
            return (self.point('empty'),)
        points = [self.point('finite', i) for i, path in enumerate(self.finite_paths)
                  if len(path) == width]
        for i, tail in enumerate(self.tails):
            extra = width - len(self.head) - len(tail)
            if extra >= 0 and extra % 21 == 0:
                points.append(self.point('pump', i, extra // 21))
        return tuple(points)

    def count(self, width):
        natural(width, 'width')
        finite, pump = self.data['finite'], self.data['pump']
        return ((finite[width] if width < len(finite) else 0)
                + sum(c for d, c in enumerate(pump) if width >= d and (width - d) % 21 == 0))

    def unrank(self, width, rank):
        """Select a state by catalogue order; this is not lexicographic order."""
        natural(rank, 'rank')
        for point in self.at_width(width):
            period = 1 if width <= 1 else 21
            if rank < period:
                return self.point(point.kind, point.index, point.repetitions, rank)
            rank -= period
        raise ValueError('rank outside the catalogue at this width')

    def coordinate(self, point, index):
        natural(index, 'index')
        width = self.width(point)
        if index >= width:
            raise ValueError('coordinate outside the state')
        if point.kind == 'pump':
            pump = self.pumps[point.index]
            return pump.coordinate(pump.point(point.repetitions, point.phase), index)
        return sum(i - h[point.phase % 21] == index
                   for i, (h, _) in enumerate(self.finite_profiles[point.index], 1))

    def materialize(self, point, max_width=1000000):
        natural(max_width, 'max_width', 1)
        width = self.width(point)
        if width > max_width:
            raise PumpLimit('explicit endpoint width budget')
        if point.kind == 'pump':
            pump = self.pumps[point.index]
            return pump.materialize(pump.point(point.repetitions, point.phase), max_width)
        if point.kind == 'empty':
            return ()
        result = [0] * width
        for i, (h, _) in enumerate(self.finite_profiles[point.index], 1):
            result[i - h[point.phase % 21]] += 1
        return tuple(result)

    def power(self, point, elapsed):
        natural(elapsed, 'elapsed')
        self.width(point)
        if point.kind == 'pump':
            pump = self.pumps[point.index]
            result = pump.power(pump.point(point.repetitions, point.phase), elapsed)
            result['endpoint'] = self.point('pump', point.index, point.repetitions,
                                            result['endpoint'].phase)
            return result
        if point.kind == 'empty':
            visits = 0
        else:
            last = self.finite_profiles[point.index][-1][0]
            laps, remainder = divmod(elapsed, 21)
            visits = laps * last.count(1) + sum(last[(point.phase + t) % 21] == 1
                                              for t in range(1, remainder + 1))
        return dict(endpoint=self.point(point.kind, point.index, 0, point.phase + elapsed),
                    elapsed=elapsed, terminal_visits=visits, terminal_parity=visits % 2)

    def completion(self, point):
        self.width(point)
        if point.kind == 'pump':
            pump = self.pumps[point.index]
            elapsed = (pump.tail_delays[point.phase % 21]
                       + self.loop_clock * point.repetitions + self.head_clock)
            result = self.power(point, elapsed)
            result['work'] = dict(affine_clock_terms=3, output_integer_bits=elapsed.bit_length())
            return result
        elapsed, probes = 0, 0
        profiles = () if point.kind == 'empty' else self.finite_profiles[point.index]
        for h, _ in reversed(profiles):
            for delay in range(1, 22):
                probes += 1
                if h[(point.phase + elapsed + delay) % 21] == 1:
                    elapsed += delay
                    break
            else:
                raise ValueError('profile without a contact')
        result = self.power(point, elapsed)
        result['work'] = dict(finite_contact_probes=probes)
        return result


def catalogue():
    path = Path(__file__).with_name('results') / 'period21-normal-form-certificate.json'
    return Catalogue(json.loads(path.read_text()))
