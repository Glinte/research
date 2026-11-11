"""Exact silent-prefix kernels inside the recursive erasure-profile counter.

Recognition uses an all-width theorem. It is charged, including failed
probes. Kernels replace actual recursive construction; no unknown period
or externally computed deletion code is supplied to the counter.
"""

from bounded_three import TAIL_CYCLES
from erasure_profiles import Code, Profile, ProfileEngine, ProfileLimit, Shield
from erasure_marginal_clock import natural
from silent_prefix_kernels import prefix_profile, recognized_plan


def finite_marker_events(cycle, phase, marker, charge, horizon=None):
    """Events of a balanced tail marker, from a certified cycle of at most 5 phases."""
    elapsed, events, limit = 0, [], marker * len(cycle)
    while marker and (horizon is None or elapsed < horizon):
        elapsed += 1
        assert elapsed <= limit
        charge('kernel_marker_ticks')
        row = cycle[(phase + elapsed) % len(cycle)]
        charge('kernel_contact_coordinates', marker - 1)
        if sum(row[:marker - 1]) == marker - 1:
            events.append(elapsed)
            marker -= 1
    charge('kernel_event_coordinates', len(events))
    return tuple(events)


class AnalyticProfileEngine(ProfileEngine):
    def kernel_profile(self, source, steps, plan):
        self.charge('kernel_power_answers')
        blocks, cut, tail = plan
        if blocks:
            after, events = prefix_profile(blocks, steps, self.charge)
            visits = 0
            if cut < len(source):
                self.charge('kernel_suffix_copy_coordinates', len(source) - cut)
                right = self._power(source[cut:], steps)
                self.charge('kernel_endpoint_join_coordinates', len(source))
                after += right.state
                for k, times in right.events.items():
                    self.charge('kernel_shifted_labels')
                    if k:
                        events[cut + k] = times
                visits = right.visits
        else:
            width, phase = tail
            cycle = TAIL_CYCLES[width]
            after = cycle[(phase + steps) % len(cycle)]
            events = {k: finite_marker_events(cycle, phase, k, self.charge, steps)
                      for k in self.labels(source)}
            laps, remainder = divmod(steps, len(cycle))
            visits = (laps * sum(x[-1] for x in cycle) +
                      sum(cycle[(phase + t) % len(cycle)][-1] for t in range(1, remainder + 1)))
            self.charge('kernel_visit_table_entries', len(cycle) + remainder)
        return self.profile(source, after, steps, visits, events)

    def kernel_code(self, source, plan):
        self.charge('kernel_code_answers')
        blocks, cut, tail = plan
        if blocks:
            self.charge('kernel_shield_blocks', len(blocks))
            return Shield(cut)
        width, phase = tail
        cycle = TAIL_CYCLES[width]
        events = {k: finite_marker_events(cycle, phase, k, self.charge)
                  for k in self.labels(source)}
        self.charge('kernel_code_event_coordinates', sum(map(len, events.values())))
        return Code(source, events)

    def _power(self, source, steps):
        if not source or not steps:
            return super()._power(source, steps)
        key = (source, steps)
        if self.power_cache:
            self.charge('kernel_cache_guard_coordinates', len(source) + 1)
            if key in self.powers:
                return super()._power(source, steps)
        plan = recognized_plan(source, self.charge)
        if plan is None:
            return super()._power(source, steps)
        self.charge('power_calls')
        if self.power_cache:
            assert self.lookup(self.powers, key, len(source) + 1, 'power') is None
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        try:
            result = self.kernel_profile(source, steps, plan)
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            self.work['kernel_power_clock'] += steps
            return result
        finally:
            self.depth -= 1

    def _code(self, source):
        self.charge('kernel_cache_guard_coordinates', len(source))
        if source in self.codes:
            return super()._code(source)
        plan = recognized_plan(source, self.charge)
        if plan is None:
            return super()._code(source)
        self.charge('code_calls')
        assert self.lookup(self.codes, source, len(source), 'code') is None
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        try:
            result = self.kernel_code(source, plan)
            self.save(self.codes, source, result, len(source))
            if isinstance(result, Code):
                self.work['kernel_code_clock'] += result.clock
            return result
        finally:
            self.depth -= 1


def count_with_analytic_profiles(width, **options):
    natural(width, 'width', 1)
    engine = AnalyticProfileEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, Profile)
            state, clock, visits = part.state, clock + part.clock, visits + part.visits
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
