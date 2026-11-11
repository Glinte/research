"""Exact canonical counting with cached prefixes and rotating quiet suffixes.

Construction and every auxiliary sweep are charged. This is a bounded
acceleration experiment, with no subexponential complexity claim.
"""

from dataclasses import dataclass

from snaperz import states, sweep


@dataclass(frozen=True)
class SafeBlock:
    endpoint: tuple
    steps: int


class QuietSuffixCounter:
    def __init__(self, quiet_width=8, prefix_budget=200000, query_budget=4096):
        if type(quiet_width) is not int or not 1 <= quiet_width <= 10:
            raise ValueError("quiet atlas width must lie in 1..10")
        if any(type(v) is not int or v < 0 for v in (prefix_budget, query_budget)):
            raise ValueError("nonnegative integer construction budgets required")
        self.prefix_budget, self.query_budget = prefix_budget, query_budget
        self.quiet_width = quiet_width
        self.quiet, self.cycles, self.cache = {}, [], {}
        self.work = dict(atlas_states=0, atlas_sweeps=0, atlas_gates=0,
                         prefix_sweeps=0, prefix_gates=0, prefix_queries=0,
                         prefix_cache_hits=0, prefix_cache_entries=0,
                         prefix_key_coordinates=0, split_coordinates=0,
                         quiet_cut_candidates=0, quiet_lookup_coordinates=0,
                         suffix_phase_lookups=0, endpoint_coordinates=0)
        for n in range(1, quiet_width + 1):
            ordered = tuple(states(n))
            pending = set(ordered)
            self.work['atlas_states'] += len(pending)
            for start in ordered:
                if start not in pending:
                    continue
                current, cycle = start, []
                while True:
                    pending.remove(current)
                    cycle.append(current)
                    current = sweep(current)
                    self.work['atlas_sweeps'] += 1
                    self.work['atlas_gates'] += n - 1
                    if current == start:
                        break
                if all(x[-1] == 0 for x in cycle):
                    index = len(self.cycles)
                    self.cycles.append(tuple(cycle))
                    for phase, state in enumerate(cycle):
                        self.quiet[state] = index, phase

    def split(self, state):
        """Maximal suffix tiled by balanced blocks in the paid quiet atlas.

        A quiet block need not be prime; greedy prime decomposition would
        incorrectly miss phases of the same quiet cycle.
        """
        cuts, surplus = [0], 0
        self.work['split_coordinates'] += len(state)
        for i, value in enumerate(state, 1):
            surplus += value - 1
            if surplus == 0:
                cuts.append(i)
        following = {len(state): None}
        for i in range(len(cuts) - 2, -1, -1):
            start = cuts[i]
            for j in range(i + 1, len(cuts)):
                end = cuts[j]
                if end - start > self.quiet_width:
                    break
                self.work['quiet_cut_candidates'] += 1
                if end not in following:
                    continue
                self.work['quiet_lookup_coordinates'] += end - start
                if state[start:end] in self.quiet:
                    following[start] = end
                    break
        start, suffix = min(following), []
        cursor = start
        while following[cursor] is not None:
            end = following[cursor]
            suffix.append(state[cursor:end])
            cursor = end
        return state[:start], tuple(suffix)

    def _store(self, state, block):
        if state not in self.cache:
            self.work['prefix_cache_entries'] += 1
            self.work['prefix_key_coordinates'] += len(state)
        self.cache[state] = block

    def safe_prefix(self, start):
        """Return a certified no-terminal prefix excursion, possibly empty.

        For all 1<=t<=steps, A^t(start) ends in zero. Discovery stops before
        a positive terminal output, at a cache hit, or at a work cap. A cap
        yields only the actually established finite excursion.
        """
        self.work['prefix_queries'] += 1
        path, current = [], start
        while current not in self.cache:
            if (len(path) >= self.query_budget
                    or self.work['prefix_sweeps'] >= self.prefix_budget):
                break
            following = sweep(current)
            self.work['prefix_sweeps'] += 1
            self.work['prefix_gates'] += len(current) - 1
            if following[-1]:
                break
            path.append(current)
            current = following
        if current in self.cache:
            self.work['prefix_cache_hits'] += 1
            block = self.cache[current]
        else:
            block = SafeBlock(current, 0)
            self._store(current, block)
        for state in reversed(path):
            block = SafeBlock(block.endpoint, block.steps + 1)
            self._store(state, block)
        return self.cache[start]

    def advance_suffix(self, suffix, steps):
        out = []
        for state in suffix:
            index, phase = self.quiet[state]
            cycle = self.cycles[index]
            out.extend(cycle[(phase + steps) % len(cycle)])
            self.work['suffix_phase_lookups'] += 1
        return tuple(out)

    def macro(self, state):
        """Try one certified jump. A nonempty quiet suffix certifies parity 0."""
        prefix, suffix = self.split(state)
        if not suffix or not prefix:
            return None
        reused = prefix in self.cache
        block = self.safe_prefix(prefix)
        if not block.steps:
            return None
        endpoint = block.endpoint + self.advance_suffix(suffix, block.steps)
        self.work['endpoint_coordinates'] += len(endpoint)
        return endpoint, block.steps, reused

    def count(self, n, iteration_budget=1000000):
        if type(n) is not int or n < 1:
            raise ValueError("positive integer width required")
        if type(iteration_budget) is not int or iteration_budget < 1:
            raise ValueError("positive integer iteration budget required")
        root = current = (n,) + (0,) * (n - 1)
        elapsed = visits = literal = jumps = reused_jumps = skipped = largest = 0
        largest_certificate = None
        for iterations in range(1, iteration_budget + 1):
            before, construction_before = current, self.work['prefix_sweeps']
            jump = self.macro(current)
            if jump is None:
                visits += current[-1]
                current = sweep(current)
                elapsed += 1
                literal += 1
            else:
                current, steps, reused = jump
                elapsed += steps
                skipped += steps
                jumps += 1
                reused_jumps += int(reused)
                if steps > largest:
                    largest = steps
                    largest_certificate = dict(source=before, endpoint=current, steps=steps,
                                               new_prefix_sweeps=self.work['prefix_sweeps'] - construction_before,
                                               prefix_cached_at_entry=reused)
            if current == root:
                epsilon = visits % 2 if n > 1 else 0
                result = dict(status='exact', width=n, period=elapsed,
                              terminal_visits=visits, epsilon=epsilon,
                              pulses=(1 + epsilon) * elapsed - n + 1)
                break
        else:
            result = dict(status='iteration_budget', width=n, elapsed=elapsed,
                          state=current, terminal_visits_so_far=visits)
        result.update(iterations=iterations, literal_sweeps=literal,
                      literal_gates=literal * (n - 1), jumps=jumps,
                      reused_prefix_jumps=reused_jumps, skipped_sweeps=skipped,
                      largest_jump=largest, largest_jump_certificate=largest_certificate,
                      work=dict(self.work))
        result['total_gate_evaluations'] = (result['literal_gates']
                                           + self.work['atlas_gates']
                                           + self.work['prefix_gates'])
        return result
