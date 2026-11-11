"""Recursive erasure codes and ordinary powers carrying all prefix markers.

No period or deletion code is supplied by an external catalogue. Budgets
cover literal sweeps, selected operations, and retained record references.
They are execution guards, not complete bit-work or resident-memory bounds.
"""

from collections import Counter
from dataclasses import dataclass

from completion_from_code import catalan
from erasure_marginal_clock import natural
from snaperz import sweep


class ProfileLimit(Exception):
    pass


@dataclass(frozen=True)
class Profile:
    source: tuple
    state: tuple
    clock: int
    visits: int
    events: dict


@dataclass(frozen=True)
class Code:
    source: tuple
    events: dict

    @property
    def clock(self):
        return self.events[len(self.source)][-1] if self.source else 0


@dataclass(frozen=True)
class Shield:
    width: int


class ProfileEngine:
    def __init__(self, sweep_cap=2_000_000, operation_cap=30_000_000,
                 record_cap=200_000, cut_rule='largest', power_cache=True):
        for value, name in ((sweep_cap, 'sweep_cap'),
                            (operation_cap, 'operation_cap'),
                            (record_cap, 'record_cap')):
            natural(value, name)
        if cut_rule not in ('largest', 'balanced'):
            raise ValueError('unknown cut rule')
        if type(power_cache) is not bool:
            raise ValueError('power_cache must be Boolean')
        self.sweep_cap, self.operation_cap = sweep_cap, operation_cap
        self.record_cap, self.cut_rule = record_cap, cut_rule
        self.power_cache = power_cache
        self.codes, self.powers = {}, {}
        self.work = Counter()
        self.active_records = 0
        self.depth = 0

    def charge(self, key, amount=1):
        self.work[key] += amount
        self.work['selected_operations'] += amount
        if self.work['selected_operations'] > self.operation_cap:
            raise ProfileLimit('operation_cap')

    def hold(self, amount=1):
        self.active_records += amount
        total = self.active_records + len(self.codes) + len(self.powers)
        if total > self.record_cap:
            self.active_records -= amount
            raise ProfileLimit('record_cap')
        self.work['peak_record_references'] = max(
            self.work['peak_record_references'], total)

    def labels(self, state):
        mass = 0
        result = [0]
        self.charge('prefix_scan_coordinates', len(state))
        for k, value in enumerate(state, 1):
            mass += value
            if mass == k:
                result.append(k)
        return result

    def profile(self, source, state, clock, visits, events):
        self.charge('profile_records')
        self.charge('profile_labels', len(events))
        self.charge('profile_event_coordinates', sum(map(len, events.values())))
        return Profile(source, state, clock, visits, events)

    def identity(self, state, clock=0):
        assert not clock or not state
        return self.profile(state, state, clock, 0,
                            {k: () for k in self.labels(state)})

    def literal(self, state, kind='scalar'):
        if self.work['literal_sweeps'] >= self.sweep_cap:
            raise ProfileLimit('sweep_cap')
        self.charge('literal_sweeps')
        self.work[kind + '_sweeps'] += 1
        self.charge('literal_gates', max(0, len(state) - 1))
        return sweep(state)

    def single(self, state):
        after = self.literal(state)
        events = {k: ((1,) if k and after[k - 1] > 0 else ())
                  for k in self.labels(state)}
        return self.profile(state, after, 1, after[-1] if after else 0, events)

    def compose(self, first, second):
        if first.state != second.source:
            raise ValueError('profile endpoints do not match')
        self.charge('compositions')
        events = {}
        for k, before in first.events.items():
            tail = second.events[k - len(before)]
            events[k] = before + tuple(first.clock + t for t in tail)
        return self.profile(first.source, second.state,
                            first.clock + second.clock,
                            first.visits + second.visits, events)

    def repeat(self, loop, copies):
        natural(copies, 'copies')
        if loop.source != loop.state or loop.clock <= 0:
            raise ValueError('a positive loop profile is required')
        self.charge('loop_repetitions')
        events = {}
        for k in loop.events:
            marker, lap, output = k, 0, []
            while lap < copies:
                self.charge('loop_marker_applications')
                emitted = loop.events[marker]
                if not emitted:
                    break
                output.extend(lap * loop.clock + t for t in emitted)
                marker -= len(emitted)
                lap += 1
            events[k] = tuple(output)
        return self.profile(loop.source, loop.state, loop.clock * copies,
                            loop.visits * copies, events)

    def lookup(self, cache, key, width, kind):
        self.charge(kind + '_lookups')
        self.charge('lookup_key_coordinates', width)
        answer = cache.get(key)
        if answer is not None:
            self.work[kind + '_cache_hits'] += 1
        return answer

    def save(self, cache, key, value, width):
        assert key not in cache
        self.hold()
        self.active_records -= 1
        cache[key] = value
        self.charge('stored_records')
        self.charge('stored_key_coordinates', width)
        if isinstance(value, (Profile, Code)):
            self.charge('stored_event_coordinates', sum(map(len, value.events.values())))

    def _choose(self, state):
        cuts = self.labels(state)[1:-1]
        if not cuts:
            return None
        return (cuts[-1] if self.cut_rule == 'largest' else
                min(cuts, key=lambda k: abs(len(state) - 2 * k)))

    def jump(self, state, cut, code, clock):
        """Profile of a full or truncated proper-prefix completion."""
        assert 0 < cut < len(state) and code.source == state[:cut]
        assert 0 < clock <= code.clock
        self.charge('completion_jumps')
        labels = self.labels(state)
        events = {k: [t for t in code.events[k] if t <= clock]
                  for k in labels if k <= cut}
        markers = {k: k - cut for k in labels if k > cut}
        for k in markers:
            events[k] = []
        suffix, elapsed, visits, arrivals = state[cut:], 0, 0, 0

        def idle(gap):
            nonlocal suffix, elapsed, visits
            if not gap:
                return
            part = self._power(suffix, gap)
            for k, marker in markers.items():
                self.charge('driven_marker_applications')
                emitted = part.events[marker]
                events[k].extend(elapsed + t for t in emitted)
                markers[k] -= len(emitted)
            suffix = part.state
            visits += part.visits
            elapsed += gap

        for event in code.events[cut]:
            if event > clock:
                break
            idle(event - elapsed - 1)
            suffix = self.literal((1,) + suffix, 'arrival')
            for k, marker in markers.items():
                self.charge('driven_marker_applications')
                emitted = int(suffix[marker] > 0)
                markers[k] = marker + 1 - emitted
                if emitted:
                    events[k].append(event)
            visits += suffix[-1]
            elapsed = event
            arrivals += 1
        idle(clock - elapsed)
        if arrivals == cut:
            remaining = ()
        else:
            remaining = self._power(state[:cut], clock).state[:cut - arrivals]
        after = remaining + suffix
        assert len(after) == len(state)
        for k, marker in markers.items():
            assert k - len(events[k]) == cut - arrivals + marker
        return self.profile(state, after, clock, visits,
                            {k: tuple(times) for k, times in events.items()})

    def split(self, state, cut, clock):
        """The caller has already certified the proper prefix is shielded."""
        assert 0 < cut < len(state)
        self.charge('shield_splits')
        left = self._power(state[:cut], clock)
        right = self._power(state[cut:], clock)
        assert not left.events[cut] and left.visits == 0
        events = {k: (left.events[k] if k <= cut else right.events[k - cut])
                  for k in self.labels(state)}
        return self.profile(state, left.state + right.state, clock,
                            right.visits, events)

    def macro(self, state, horizon=None):
        cut = self._choose(state)
        if cut is None or horizon == 1:
            return self.single(state)
        answer = self._code(state[:cut])
        if isinstance(answer, Shield):
            if horizon is None:
                return answer
            return self.split(state, answer.width, horizon)
        duration = answer.clock if horizon is None else min(horizon, answer.clock)
        return self.jump(state, cut, answer, duration)

    def code(self, source):
        return self._code(catalan(source, allow_empty=True))

    def _code(self, source):
        self.charge('code_calls')
        known = self.lookup(self.codes, source, len(source), 'code')
        if known is not None:
            return known
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        retained = 0
        try:
            current, elapsed = source, 0
            events = {k: [] for k in self.labels(source)}
            seen = set()
            answer = None
            while current:
                self.charge('code_macro_steps')
                self.charge('seen_key_coordinates', len(current))
                if current in seen:
                    answer = Shield(len(current))
                    self.work['repeated_erasure_states'] += 1
                    break
                self.hold()
                retained += 1
                seen.add(current)
                known = self.lookup(self.codes, current, len(current), 'code')
                if isinstance(known, Shield):
                    answer = known
                    break
                if isinstance(known, Code):
                    part_events, duration = known.events, known.clock
                    after = ()
                    self.work['code_reused_clock'] += duration
                else:
                    part = self.macro(current)
                    if isinstance(part, Shield):
                        answer = part
                        break
                    part_events, duration = part.events, part.clock
                    after = part.state[:len(current) - len(part.events[len(current)])]
                for k, output in events.items():
                    self.charge('code_marker_applications')
                    output.extend(elapsed + t for t in part_events[k - len(output)])
                elapsed += duration
                current = after
            if answer is None:
                answer = Code(source, {k: tuple(ts) for k, ts in events.items()})
                assert all(len(ts) == k for k, ts in answer.events.items())
                assert answer.clock == elapsed
            self.save(self.codes, source, answer, len(source))
            return answer
        finally:
            self.active_records -= retained
            self.depth -= 1

    def power(self, source, steps):
        natural(steps, 'steps')
        return self._power(catalan(source, allow_empty=True), steps)

    def _power(self, source, steps):
        self.charge('power_calls')
        key = (source, steps)
        if self.power_cache:
            known = self.lookup(self.powers, key, len(source) + 1, 'power')
            if known is not None:
                return known
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        retained = 0
        try:
            result = self.identity(source, steps if not source else 0)
            seen, edges = {}, []
            while result.clock < steps:
                self.charge('power_macro_steps')
                state = result.state
                self.charge('seen_key_coordinates', len(state))
                known = seen.get(state)
                if known is not None:
                    start, index = known
                    period = result.clock - start
                    copies = (steps - result.clock) // period
                    if copies:
                        loop = self.identity(state)
                        for edge in edges[index:]:
                            loop = self.compose(loop, edge)
                        assert loop.clock == period and loop.state == state
                        result = self.compose(result, self.repeat(loop, copies))
                        self.work['cycle_skipped_clock'] += period * copies
                        if result.clock == steps:
                            break
                    # The remainder is shorter than this discovered loop.
                    self.active_records -= retained
                    retained = 0
                    seen, edges = {}, []
                self.hold()
                retained += 1
                seen[result.state] = (result.clock, len(edges))
                part = self.macro(result.state, steps - result.clock)
                assert isinstance(part, Profile)
                self.hold()
                retained += 1
                edges.append(part)
                result = self.compose(result, part)
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            return result
        finally:
            self.active_records -= retained
            self.depth -= 1


def count_with_profiles(width, **options):
    natural(width, 'width', 1)
    engine = ProfileEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, Profile)  # every canonical prefix erodes
            state = part.state
            clock += part.clock
            visits += part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return {'status': 'complete', 'width': width, 'period': clock,
                        'terminal_visits': visits, 'epsilon': epsilon,
                        'pulses': (1 + epsilon) * clock - width + 1,
                        'work': dict(engine.work)}
    except ProfileLimit as error:
        return {'status': str(error), 'width': width,
                'completed_elapsed': clock, 'last_completed_state': state,
                'work': dict(engine.work)}
