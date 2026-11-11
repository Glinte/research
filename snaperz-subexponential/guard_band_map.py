"""An explicit band-surgery representation of the guarded sweep.

This enumerates the Catalan domain. It is a diagnostic construction,
not a compressed map or an accelerated canonical counter.
"""

from collections import Counter
from dataclasses import dataclass
from math import comb

from snaperz import catalan_number, states
from whirling_recognition import bottom_swap, ordinary_gate


def band_count(n):
    if type(n) is not int or n < 1:
        raise ValueError("a positive integer width is required")
    return comb(2 * n - 2, n - 3) if n >= 3 else 0


def cycle_labels(permutation):
    labels = [-1] * len(permutation)
    cycles = []
    for start in range(len(permutation)):
        if labels[start] >= 0:
            continue
        cycle, current = [], start
        while labels[current] < 0:
            labels[current] = len(cycles)
            cycle.append(current)
            current = permutation[current]
        if current != start:
            raise ValueError("not a permutation")
        cycles.append(tuple(cycle))
    return cycles, labels


class Components:
    def __init__(self, size):
        self.parent = list(range(size))
        self.count = size

    def find(self, vertex):
        while self.parent[vertex] != vertex:
            self.parent[vertex] = self.parent[self.parent[vertex]]
            vertex = self.parent[vertex]
        return vertex

    def join(self, first, second):
        first, second = self.find(first), self.find(second)
        if first == second:
            return False
        self.parent[second] = first
        self.count -= 1
        return True


@dataclass
class BandMap:
    width: int
    domain: tuple
    ordinary: tuple
    layers: tuple
    boundary: tuple
    work: dict

    def bands(self):
        # Right multiplication O D_(n-2) ... D_0 swaps outgoing arrows.
        for layer in reversed(self.layers):
            yield from layer

    def inventory(self):
        vertices, vertex_at = cycle_labels(self.ordinary)
        faces, face_at = cycle_labels(self.boundary)
        components = Components(len(vertices))
        for first, second in self.bands():
            components.join(vertex_at[first], vertex_at[second])
        rows = {}
        for vertex, cycle in enumerate(vertices):
            key = components.find(vertex)
            row = rows.setdefault(key, dict(vertices=0, bands=0, faces=0, states=0))
            row["vertices"] += 1
            row["states"] += len(cycle)
        for first, _ in self.bands():
            rows[components.find(vertex_at[first])]["bands"] += 1
        for cycle in faces:
            key = components.find(vertex_at[cycle[0]])
            assert all(components.find(vertex_at[x]) == key for x in cycle)
            rows[key]["faces"] += 1
        for row in rows.values():
            twice = 2 - row["vertices"] + row["bands"] - row["faces"]
            assert twice >= 0 and twice % 2 == 0
            row["genus"] = twice // 2
        root = self.domain.index((self.width,) + (0,) * (self.width - 1))
        cycle = faces[face_at[root]]
        period = len(cycle)
        visits = sum(self.domain[x][-1] for x in cycle)
        parity = visits % 2 if self.width >= 2 else 0
        return dict(
            width=self.width, states=len(self.domain), bands=band_count(self.width),
            ordinary_cycles=len(vertices), snaperz_cycles=len(faces),
            components=components.count, genus=sum(row["genus"] for row in rows.values()),
            component_inventory=sorted(rows.values(), key=lambda row: tuple(row.values())),
            canonical_component_states=rows[components.find(vertex_at[root])]["states"],
            canonical_period=period, canonical_terminal_visits=visits,
            canonical_pulses=(1 + parity) * period - self.width + 1,
            ordinary_cycle_lengths=sorted(Counter(map(len, vertices)).items()),
            snaperz_cycle_lengths=sorted(Counter(map(len, faces)).items()),
            construction_work=dict(self.work),
        )

    def check_band_attachments(self):
        """Independently count handle-creating attachments; small audits only."""
        vertices, vertex_at = cycle_labels(self.ordinary)
        components = Components(len(vertices))
        current = list(self.ordinary)
        splits = joins = handles = cycle_entries = 0
        for first, second in self.bands():
            cycles, at = cycle_labels(current)
            cycle_entries += len(current)
            merged_components = components.join(vertex_at[first], vertex_at[second])
            if at[first] == at[second]:
                assert not merged_components
                splits += 1
                expected = len(cycles) + 1
            else:
                joins += 1
                handles += not merged_components
                expected = len(cycles) - 1
            current[first], current[second] = current[second], current[first]
            after, _ = cycle_labels(current)
            cycle_entries += len(current)
            assert len(after) == expected
        assert tuple(current) == self.boundary
        assert handles == self.inventory()["genus"]
        return dict(splits=splits, joins=joins, handles=handles,
                    explicit_cycle_entries=cycle_entries)


def build_map(width, max_states=20000):
    if type(width) is not int or width < 1:
        raise ValueError("a positive integer width is required")
    if type(max_states) is not int or max_states < 1:
        raise ValueError("a positive explicit-state budget is required")
    size = catalan_number(width)
    if size > max_states:
        raise ValueError("the explicit Catalan-state budget is exceeded")
    domain = tuple(states(width))
    index = {state: i for i, state in enumerate(domain)}
    prefix = list(range(size))
    layers = []
    for gate in range(width - 1):
        inverse = [0] * size
        for source, target in enumerate(prefix):
            inverse[target] = source
        edges = []
        for source, state in enumerate(domain):
            other = index[bottom_swap(state, gate)]
            if source < other:
                edges.append((inverse[source], inverse[other]))
        layers.append(tuple(edges))
        prefix = [index[ordinary_gate(domain[target], gate)] for target in prefix]
    boundary = prefix.copy()
    for layer in reversed(layers):
        for first, second in layer:
            boundary[first], boundary[second] = boundary[second], boundary[first]
    actual_bands = sum(map(len, layers))
    assert actual_bands == band_count(width)
    work = dict(explicit_states=size, ordinary_gate_evaluations=(width - 1) * size,
                guarded_swap_evaluations=(width - 1) * size,
                prefix_inverse_entries=(width - 1) * size,
                stored_bands=actual_bands, boundary_arrow_swaps=actual_bands)
    return BandMap(width, domain, tuple(prefix), tuple(layers), tuple(boundary), work)
