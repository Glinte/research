"""First support-reaching times close on exact ordinary power profiles.

A finite zero-boundary guard is constructed by padding a surplus prefix
to a smaller Catalan word. No contact clock is supplied as an oracle.
"""

from dataclasses import dataclass

from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileEngine, ProfileLimit, catalan
from reset_coupling import deficit_factors


@dataclass(frozen=True)
class ReachEnvelope:
    start: int
    times: tuple

    @property
    def maximum(self):
        return self.start + len(self.times)

    def first(self, cut):
        if cut <= self.start:
            return 0
        return self.times[cut - self.start - 1] if cut <= self.maximum else None


@dataclass(frozen=True)
class ReachProfile(Profile):
    reach: ReachEnvelope

    @property
    def reaches(self):
        """Optional dense readout, outside the constructor's compact format."""
        return (0,) * (self.reach.start + 1) + self.reach.times + (None,) * (len(self.source) - self.reach.maximum)


class ReachProfileEngine(ProfileEngine):
    def profile(self, source, state, clock, visits, events, reaches):
        self.charge('profile_records')
        self.charge('profile_labels', len(events))
        self.charge('profile_event_coordinates', sum(map(len, events.values())))
        self.charge('reach_profile_references')
        assert reaches.maximum <= len(source)
        return ReachProfile(source, state, clock, visits, events, reaches)

    def initial_reaches(self, state):
        last = len(state)
        while last:
            self.charge('reach_source_coordinates')
            if state[last - 1]:
                break
            last -= 1
        self.charge('reach_envelopes')
        return ReachEnvelope(last, ())

    def merge_reaches(self, before, following, offset=0, elapsed=0):
        self.charge('reach_merge_tests')
        if offset + following.maximum <= before.maximum:
            return before
        extra = tuple(elapsed + following.first(j - offset)
                      for j in range(before.maximum + 1, offset + following.maximum + 1))
        self.charge('reach_record_coordinates', len(before.times) + len(extra))
        self.charge('reach_envelopes')
        return ReachEnvelope(before.start, before.times + extra)

    def shifted_reaches(self, width, offset, part):
        self.charge('reach_envelopes')
        assert offset + part.reach.maximum <= width
        return ReachEnvelope(offset + part.reach.start, part.reach.times)

    def identity(self, state, clock=0):
        assert not clock or not state
        return self.profile(state, state, clock, 0,
                            {k: () for k in self.labels(state)}, self.initial_reaches(state))

    def single(self, state):
        after = self.literal(state)
        events = {k: ((1,) if k and after[k - 1] > 0 else ()) for k in self.labels(state)}
        reaches = self.merge_reaches(self.initial_reaches(state), self.initial_reaches(after), elapsed=1)
        return self.profile(state, after, 1, after[-1] if after else 0, events, reaches)

    def compose(self, first, second):
        if first.state != second.source:
            raise ValueError('profile endpoints do not match')
        self.charge('compositions')
        events = {}
        for k, before in first.events.items():
            events[k] = before + tuple(first.clock + t for t in second.events[k - len(before)])
        reaches = self.merge_reaches(first.reach, second.reach, elapsed=first.clock)
        return self.profile(first.source, second.state, first.clock + second.clock,
                            first.visits + second.visits, events, reaches)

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
        reaches = loop.reach if copies else self.initial_reaches(loop.source)
        return self.profile(loop.source, loop.state, loop.clock * copies,
                            loop.visits * copies, events, reaches)

    def save(self, cache, key, value, width):
        super().save(cache, key, value, width)
        if isinstance(value, ReachProfile):
            self.charge('stored_reach_references')

    def jump(self, state, cut, code, clock):
        assert 0 < cut < len(state) and code.source == state[:cut]
        assert 0 < clock <= code.clock
        self.charge('completion_jumps')
        labels = self.labels(state)
        events = {k: [t for t in code.events[k] if t <= clock] for k in labels if k <= cut}
        markers = {k: k - cut for k in labels if k > cut}
        events.update({k: [] for k in markers})
        suffix, elapsed, visits, arrivals = state[cut:], 0, 0, 0
        reaches = self.initial_reaches(state)

        def idle(gap):
            nonlocal suffix, elapsed, visits, reaches
            if not gap:
                return
            part = self._power(suffix, gap)
            reaches = self.merge_reaches(reaches, part.reach, cut - arrivals, elapsed)
            for k, marker in markers.items():
                self.charge('driven_marker_applications')
                emitted = part.events[marker]
                events[k].extend(elapsed + t for t in emitted)
                markers[k] -= len(emitted)
            suffix, visits, elapsed = part.state, visits + part.visits, elapsed + gap

        for event in code.events[cut]:
            if event > clock:
                break
            idle(event - elapsed - 1)
            suffix = self.literal((1,) + suffix, 'arrival')
            reaches = self.merge_reaches(reaches, self.initial_reaches(suffix), cut - arrivals - 1, event)
            for k, marker in markers.items():
                self.charge('driven_marker_applications')
                emitted = int(suffix[marker] > 0)
                markers[k] = marker + 1 - emitted
                if emitted:
                    events[k].append(event)
            visits, elapsed, arrivals = visits + suffix[-1], event, arrivals + 1
        idle(clock - elapsed)
        remaining = () if arrivals == cut else self._power(state[:cut], clock).state[:cut - arrivals]
        after = remaining + suffix
        assert len(after) == len(state)
        return self.profile(state, after, clock, visits,
                            {k: tuple(times) for k, times in events.items()}, reaches)

    def split(self, state, cut, clock):
        assert 0 < cut < len(state)
        self.charge('shield_splits')
        left, right = self._power(state[:cut], clock), self._power(state[cut:], clock)
        assert not left.events[cut] and left.visits == 0
        events = {k: left.events[k] if k <= cut else right.events[k - cut] for k in self.labels(state)}
        return self.profile(state, left.state + right.state, clock, right.visits, events,
                            self.shifted_reaches(len(state), cut, right))

    def before_contact(self, source, cut, horizon):
        """Return the exact safe prefix and first contact, if within horizon.

        Every macro supplies its own first-reaching times. A contacting
        macro is truncated by one paid ordinary power query when needed.
        Already completed safe macros are not replayed.
        """
        natural(horizon, 'horizon')
        natural(cut, 'cut', 1)
        source = catalan(source)
        if cut > len(source):
            raise ValueError('cut within source required')
        result = self.identity(source)
        if result.reach.first(cut) is not None:
            raise ValueError('source already reaches the guarded cell')
        self.charge('stop_calls')
        seen, edges, retained = {}, [], 0
        try:
            while result.clock < horizon:
                self.charge('stop_macro_steps')
                state = result.state
                self.charge('stop_seen_key_coordinates', len(state))
                known = seen.get(state)
                if known is not None:
                    start, index = known
                    period = result.clock - start
                    copies = (horizon - result.clock) // period
                    if copies:
                        loop = self.identity(state)
                        for edge in edges[index:]:
                            loop = self.compose(loop, edge)
                        assert loop.clock == period and loop.reach.first(cut) is None
                        result = self.compose(result, self.repeat(loop, copies))
                        self.work['stop_loop_clock'] += period * copies
                        if result.clock == horizon:
                            break
                    self.active_records -= retained
                    seen, edges, retained = {}, [], 0
                self.hold()
                retained += 1
                seen[state] = result.clock, len(edges)
                part = self.macro(state, horizon - result.clock)
                assert isinstance(part, ReachProfile)
                contact = part.reach.first(cut)
                if contact is not None:
                    assert contact > 0
                    time = result.clock + contact
                    if contact > 1:
                        self.charge('stop_truncation_queries')
                        result = self.compose(result, self._power(state, contact - 1))
                    assert result.clock == time - 1 and result.reach.first(cut) is None
                    self.work['stop_contact_answers'] += 1
                    return result, time
                self.hold()
                retained += 1
                edges.append(part)
                result = self.compose(result, part)
            return result, None
        finally:
            self.active_records -= retained


class VacuumGuardEngine(ReachProfileEngine):
    def __init__(self, guard_minimum_width=12, guard_minimum_horizon=128,
                 guard_horizon=435, guard_cut_rule='right', nested_guards=False, **options):
        for value, name in ((guard_minimum_width, 'guard_minimum_width'),
                            (guard_minimum_horizon, 'guard_minimum_horizon'),
                            (guard_horizon, 'guard_horizon')):
            natural(value, name, 1)
        self.guard_minimum_width = guard_minimum_width
        self.guard_minimum_horizon = guard_minimum_horizon
        self.guard_horizon = guard_horizon
        if guard_cut_rule not in ('right', 'balanced') or type(nested_guards) is not bool:
            raise ValueError('valid guard cut rule and Boolean nesting policy required')
        self.guard_cut_rule, self.nested_guards = guard_cut_rule, nested_guards
        self.guard_depth = 0
        super().__init__(**options)

    def choose_guard(self, state):
        mass, best = 0, None
        self.charge('guard_scan_coordinates', len(state))
        for cut, value in enumerate(state, 1):
            mass += value
            if value == 0 and cut < mass < len(state):
                if self.guard_cut_rule == 'right' and cut < len(state) // 2:
                    continue
                candidate = ((max(mass, len(state) - cut) if self.guard_cut_rule == 'balanced' else mass),
                             mass, -cut)
                if best is None or candidate < best:
                    best = candidate
        return (best[1], -best[2]) if best is not None else None

    def guarded(self, state, mass, cut, horizon):
        natural(horizon, 'horizon')
        if not 0 < cut < mass < len(state) or state[cut - 1] != 0 or sum(state[:cut]) != mass:
            raise ValueError('proper zero cut with the stated positive surplus required')
        self.charge('guard_prefix_validation_coordinates', cut)
        self.hold(3)
        self.guard_depth += 1
        try:
            return self._guarded(state, mass, cut, horizon)
        finally:
            self.guard_depth -= 1
            self.active_records -= 3

    def _guarded(self, state, mass, cut, horizon):
        self.charge('guard_completion_coordinates', mass)
        completion = state[:cut] + (0,) * (mass - cut)
        left, contact = self.before_contact(completion, cut, horizon)
        self.charge('guard_contact_queries')
        self.work['guard_contacts'] += int(contact is not None)
        if left.clock < 2:
            self.work['guard_short_rejections'] += 1
            return None
        assert left.reach.first(cut) is None
        self.charge('guard_forest_coordinates', 2 * (len(state) - cut))
        words = deficit_factors(state[cut:])
        self.hold(2 * len(words))
        try:
            return self._guarded_join(state, cut, left, words)
        finally:
            self.active_records -= 2 * len(words)

    def _guarded_join(self, state, cut, left, words):
        safe = left.clock
        parts = tuple(self._power(word, safe) if word else None for word in words)
        after = left.state[:cut] + tuple(value for i, part in enumerate(parts)
                                        for value in ((0,) if i else ()) + (part.state if part else ()))
        self.charge('guard_endpoint_coordinates', len(state))
        assert len(after) == len(state)
        last = parts[-1]
        marker_offset = len(state) - len(words[-1])
        events = {}
        for k in self.labels(state):
            if k <= cut:
                events[k] = left.events[k]
            else:
                assert k >= marker_offset
                events[k] = last.events[k - marker_offset] if last else ()
        # Since mass<n, the right forest has positive mass. Its last
        # nonempty component determines support, even if empty trees follow.
        offset, final_offset, final = cut, None, None
        for part, word in zip(parts, words):
            if part is not None:
                final_offset, final = offset, part
            offset += len(word) + 1
        assert final is not None
        self.charge('guard_forest_references', len(parts))
        self.work['guard_answers'] += 1
        self.work['guard_clock'] += safe
        return self.profile(state, after, safe, last.visits if last else 0, events,
                            self.shifted_reaches(len(state), final_offset, final))

    def macro(self, state, horizon=None):
        duration = self.guard_horizon if horizon is None else min(horizon, self.guard_horizon)
        if ((self.nested_guards or not self.guard_depth)
                and len(state) >= self.guard_minimum_width and duration >= self.guard_minimum_horizon):
            plan = self.choose_guard(state)
            if plan is not None:
                answer = self.guarded(state, *plan, duration)
                if answer is not None:
                    return answer
        return super().macro(state, horizon)


def count_with_reach_guards(width, **options):
    natural(width, 'width', 1)
    engine = VacuumGuardEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, ReachProfile)
            state, clock, visits = part.state, clock + part.clock, visits + part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return dict(status='complete', width=width, period=clock, terminal_visits=visits,
                            epsilon=epsilon, pulses=(1 + epsilon) * clock - width + 1,
                            work=dict(engine.work))
    except ProfileLimit as error:
        return dict(status=str(error), width=width, completed_elapsed=clock,
                    last_completed_state=state, work=dict(engine.work))
