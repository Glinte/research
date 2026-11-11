"""Count fixed physical fibre completions under pairwise hold exclusions.

The physical reduction is exact. The counter is ordinary frontier dynamic
programming on the supplied correlation graph, not a canonical pulse counter.
"""

from dataclasses import dataclass

from fibre_compatibility import physical_controls
from fibre_readout import PackedFibre


@dataclass(frozen=True)
class HistoryExclusions:
    length: int
    edges: tuple

    def __post_init__(self):
        if type(self.length) is not int or self.length < 1:
            raise ValueError("positive integer history length required")
        clean = set()
        for edge in self.edges:
            if len(edge) != 2:
                raise ValueError("each exclusion needs two distinct times")
            u, v = edge
            if (type(u) is not int or type(v) is not int or
                    not 0 <= u < self.length or not 0 <= v < self.length or u == v):
                raise ValueError("invalid exclusion times")
            clean.add(tuple(sorted((u, v))))
        object.__setattr__(self, "edges", tuple(sorted(clean)))

    @property
    def physical_width(self):
        return 2 * self.length + 2

    def accepts(self, word):
        word = tuple(word)
        if len(word) != self.length or any(type(b) is not int or b not in (0, 1) for b in word):
            raise ValueError("binary control word of the declared length required")
        # A zero denotes the exceptional P/hold decision. Ordinary releases
        # are ones, so the known all-release canonical checkpoint is accepted.
        return all(word[u] or word[v] for u, v in self.edges)

    def witness(self, code):
        return PackedFibre(self.length + 2, self.length, code)

    def literal_count(self, max_words=1024):
        size = 1 << self.length
        if type(max_words) is not int or max_words < size:
            raise ValueError("explicit physical audit exceeds its word budget")
        accepted = 0
        work = dict(physical_sweeps=0, physical_gates=0,
                    projected_ordinary_gates=0, projected_partial_gates=0)
        for code in range(size):
            word, cost = physical_controls(self.witness(code).physical_at(0),
                                           self.length + 2, self.length)
            accepted += self.accepts(word)
            for name in work:
                work[name] += cost[name]
        return {"matching_physical_completions": accepted, "enumerated_completions": size,
                "work": work}

    def frontier_count(self, order=None, max_states=100000, max_transitions=10000000):
        """Exact count or an explicit budget result without a guessed answer.

        A selected vertex denotes a hold (physical control zero). At each
        cut a key stores selected processed vertices with unprocessed
        neighbours; its value counts compatible forgotten assignments.
        Global bit positions cost O(length) bits per key.
        """
        if any(type(v) is not int or v < 1 for v in (max_states, max_transitions)):
            raise ValueError("positive integer work budgets required")
        order = tuple(range(self.length)) if order is None else tuple(order)
        if (any(type(v) is not int for v in order) or len(order) != self.length or
                set(order) != set(range(self.length))):
            raise ValueError("order must be a permutation of all history times")
        position = {v: i for i, v in enumerate(order)}
        neighbours = [0] * self.length
        last_neighbour = [-1] * self.length
        for u, v in self.edges:
            neighbours[u] |= 1 << v
            neighbours[v] |= 1 << u
            last_neighbour[u] = max(last_neighbour[u], position[v])
            last_neighbour[v] = max(last_neighbour[v], position[u])

        # The frontier changes only when a vertex enters or its last future
        # neighbour is processed. Precomputation does not enumerate assignments.
        retiring = [0] * self.length
        for v in range(self.length):
            if last_neighbour[v] > position[v]:
                retiring[last_neighbour[v]] |= 1 << v
        frontiers, active = [], 0
        for i, v in enumerate(order):
            active &= ~retiring[i]
            if last_neighbour[v] > i:
                active |= 1 << v
            frontiers.append(active)
        width = max(mask.bit_count() for mask in frontiers)
        table = {0: 1}
        transitions, peak = 0, 1

        def result(status, processed, count=None):
            answer = {"status": status, "history_bits": self.length,
                      "physical_width": self.physical_width, "exclusions": len(self.edges),
                      "frontier_width": width, "peak_table_entries": peak,
                      "assignment_extensions": transitions, "processed_variables": processed,
                      "state_budget": max_states, "transition_budget": max_transitions,
                      "physical_sweeps_in_counter": 0}
            if count is not None:
                answer["matching_physical_completions"] = count
            return answer

        for i, v in enumerate(order):
            following = {}
            for selected, multiplicity in table.items():
                for choose in (0, 1):
                    if transitions == max_transitions:
                        return result("transition_budget", i)
                    transitions += 1
                    if choose and selected & neighbours[v]:
                        continue
                    key = (selected | ((1 << v) if choose else 0)) & frontiers[i]
                    if key not in following and len(following) == max_states:
                        return result("state_budget", i)
                    following[key] = following.get(key, 0) + multiplicity
                    peak = max(peak, len(following))
            table = following
        assert set(table) == {0}
        return result("complete", self.length, table[0])


def path_exclusions(length):
    return HistoryExclusions(length, tuple((i, i + 1) for i in range(length - 1)))


def split_matching(pairs):
    if type(pairs) is not int or pairs < 1:
        raise ValueError("positive pair count required")
    return HistoryExclusions(2 * pairs, tuple((i, i + pairs) for i in range(pairs)))


def grid_exclusions(rows, columns):
    if any(type(v) is not int or v < 1 for v in (rows, columns)):
        raise ValueError("positive grid dimensions required")
    edges = []
    for i in range(rows):
        for j in range(columns):
            v = i * columns + j
            if i + 1 < rows:
                edges.append((v, v + columns))
            if j + 1 < columns:
                edges.append((v, v + 1))
    return HistoryExclusions(rows * columns, tuple(edges))
