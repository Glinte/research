"""Recursive counter using shared contact words instead of all marker lists.

All deletion codes and repeated powers are constructed by this engine. A
contact word is not supplied as an oracle. Execution caps are diagnostics,
not a bit-complexity bound; selected operations include trace construction
and queries. The old profile engine supplies only accounting, scalar moves,
cut selection, and the common recursive scheduling interface.
"""

from dataclasses import dataclass

from contact_lattice import contact_row
from contact_trace import TraceFactory, TraceLimit
from erasure_marginal_clock import natural
from erasure_profiles import ProfileEngine, ProfileLimit, Shield


@dataclass(frozen=True)
class TraceProfile:
    source: tuple
    state: tuple
    clock: int
    visits: int
    trace: object


@dataclass(frozen=True)
class TraceCode:
    source: tuple
    trace: object
    events: tuple

    @property
    def clock(self):
        return self.trace.length


class ContactTraceEngine(ProfileEngine):
    def __init__(self, node_cap=500_000, **options):
        super().__init__(**options)
        self.traces = TraceFactory(node_cap, self.charge, self.work)

    def row(self, state):
        self.charge('contact_scan_coordinates', len(state))
        return contact_row(state)

    def profile(self, source, state, clock, visits, trace):
        assert trace.length == clock
        self.charge('profile_records')
        return TraceProfile(source, state, clock, visits, trace)

    def identity(self, state, clock=0):
        assert not clock or not state
        return self.profile(state, state, clock, 0, self.traces.constant(0, clock))

    def single(self, state):
        after = self.literal(state)
        return self.profile(state, after, 1, after[-1] if after else 0,
                            self.traces.constant(self.row(after)))

    def compose(self, first, second):
        if first.state != second.source:
            raise ValueError('profile endpoints do not match')
        self.charge('compositions')
        return self.profile(first.source, second.state,
                            first.clock + second.clock, first.visits + second.visits,
                            self.traces.concat(first.trace, second.trace))

    def repeat(self, loop, copies):
        natural(copies, 'copies')
        if loop.source != loop.state or loop.clock <= 0:
            raise ValueError('a positive loop profile is required')
        self.charge('loop_repetitions')
        return self.profile(loop.source, loop.state, loop.clock * copies,
                            loop.visits * copies, self.traces.repeat(loop.trace, copies))

    def save(self, cache, key, value, width):
        super().save(cache, key, value, width)
        if isinstance(value, TraceCode):
            self.charge('stored_event_coordinates', len(value.events))

    def jump(self, state, cut, code, clock):
        """Compose the prefix eroder and its driven suffix contact words."""
        assert 0 < cut < len(state) and code.source == state[:cut]
        assert 0 < clock <= code.clock
        self.charge('completion_jumps')
        suffix, elapsed, visits, arrivals = state[cut:], 0, 0, 0
        trace = self.traces.empty

        def idle(gap):
            nonlocal suffix, elapsed, visits, trace
            if not gap:
                return
            part = self._power(suffix, gap)
            left = self.traces.slice(code.trace, elapsed, gap)
            piece = self.traces.product(left, part.trace, cut - arrivals)
            trace = self.traces.concat(trace, piece)
            suffix = part.state
            visits += part.visits
            elapsed += gap

        for event in code.events:
            self.charge('arrival_event_coordinates')
            if event > clock:
                break
            idle(event - elapsed - 1)
            suffix = self.literal((1,) + suffix, 'arrival')
            left = self.traces.slice(code.trace, event - 1, 1)
            right = self.traces.constant(self.row(suffix))
            piece = self.traces.product(left, right, cut - arrivals - 1)
            trace = self.traces.concat(trace, piece)
            visits += suffix[-1]
            elapsed = event
            arrivals += 1
        idle(clock - elapsed)
        remaining = (() if arrivals == cut else
                     self._power(state[:cut], clock).state[:cut - arrivals])
        after = remaining + suffix
        assert len(after) == len(state)
        return self.profile(state, after, clock, visits, trace)

    def split(self, state, cut, clock):
        """A previously certified silent prefix evolves independently."""
        assert 0 < cut < len(state)
        self.charge('shield_splits')
        left = self._power(state[:cut], clock)
        right = self._power(state[cut:], clock)
        assert left.visits == 0
        trace = self.traces.product(left.trace, right.trace, cut)
        return self.profile(state, left.state + right.state, clock, right.visits, trace)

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
            trace, events, seen = self.traces.empty, [], set()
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
                if isinstance(known, TraceCode):
                    part_events, duration, piece = known.events, known.clock, known.trace
                    after = ()
                    self.work['code_reused_clock'] += duration
                else:
                    part = self.macro(current)
                    if isinstance(part, Shield):
                        answer = part
                        break
                    duration = part.clock
                    part_events = self.traces.events(part.trace, len(current))
                    after = part.state[:len(current) - len(part_events)]
                    piece = self.traces.eroding(part.trace, len(current), part_events)
                self.charge('code_event_coordinates', len(part_events))
                events.extend(elapsed + t for t in part_events)
                trace = self.traces.concat(trace, piece)
                elapsed += duration
                current = after
            if answer is None:
                answer = TraceCode(source, trace, tuple(events))
                assert len(answer.events) == len(source)
                assert answer.clock == elapsed == (events[-1] if events else 0)
            self.save(self.codes, source, answer, len(source))
            return answer
        finally:
            self.active_records -= retained
            self.depth -= 1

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
            seen = {}
            while result.clock < steps:
                self.charge('power_macro_steps')
                state = result.state
                self.charge('seen_key_coordinates', len(state))
                known = seen.get(state)
                if known is not None:
                    start, start_visits = known
                    period = result.clock - start
                    copies = (steps - result.clock) // period
                    if copies:
                        loop = self.profile(state, state, period, result.visits - start_visits,
                                            self.traces.slice(result.trace, start, period))
                        result = self.compose(result, self.repeat(loop, copies))
                        self.work['cycle_skipped_clock'] += period * copies
                        if result.clock == steps:
                            break
                    self.active_records -= retained
                    retained, seen = 0, {}
                self.hold()
                retained += 1
                seen[result.state] = (result.clock, result.visits)
                part = self.macro(result.state, steps - result.clock)
                assert isinstance(part, TraceProfile)
                result = self.compose(result, part)
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            return result
        finally:
            self.active_records -= retained
            self.depth -= 1


def count_with_contact_traces(width, **options):
    natural(width, 'width', 1)
    engine = ContactTraceEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, TraceProfile)
            state = part.state
            clock += part.clock
            visits += part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return {'status': 'complete', 'width': width, 'period': clock,
                        'terminal_visits': visits, 'epsilon': epsilon,
                        'pulses': (1 + epsilon) * clock - width + 1,
                        'work': dict(engine.work)}
    except (ProfileLimit, TraceLimit) as error:
        return {'status': str(error), 'width': width,
                'completed_elapsed': clock, 'last_completed_state': state,
                'work': dict(engine.work)}
