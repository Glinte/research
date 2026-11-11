"""Exact native color floors, shield certificates, and independent powers.

On an even sector H_3 >= kappa = 2*chi+eta at every time. The first
rightward occurrences of kappa-1,...,0 are permanent inactive cuts.
Their intervening words become ordinary Catalan factors after removing
one zero per height drop. This does not bound the remaining core power.
"""

from dataclasses import dataclass

from color_one_barrier import color_one
from cubic_boolean_invariants import second_color
from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileEngine, ProfileLimit, Shield
from local_score_obstruction import sector


@dataclass(frozen=True)
class FloorPlan:
    kappa: int
    cuts: tuple

    @property
    def shield(self):
        return self.cuts[-1]

    def widths(self, width):
        return (self.cuts[0] + self.kappa - 1,) + tuple(
            b - a - 1 for a, b in zip(self.cuts, self.cuts[1:])) + (width - self.shield,)


def floor_plan(source, charge=lambda *args: None):
    """Return certified cuts on a promised Catalan word, or None."""
    n = len(source)
    charge('floor_recognition_calls')
    if n < 6 or n % 2:
        return None
    charge('floor_color_coordinates', 4)
    kappa = 2 * color_one(source) + second_color(source)
    if not kappa:
        return None
    charge('floor_sector_coordinates', n)
    if sector(source) not in (0, 1):
        return None
    charge('floor_height_coordinates', n)
    height, target, cuts = 0, kappa - 1, []
    for k, value in enumerate(source, 1):
        height += value - 1
        if k >= 3 and height == target:
            assert source[k - 1] == 0
            cuts.append(k)
            target -= 1
            if target < 0:
                break
    assert len(cuts) == kappa
    plan = FloorPlan(kappa, tuple(cuts))
    assert min(plan.widths(n)) >= 0 and sum(plan.widths(n)) == n
    return plan


def factor_words(source, plan):
    h = plan.kappa - 1
    return (source[:plan.cuts[0]] + (0,) * h,) + tuple(
        source[a:b - 1] for a, b in zip(plan.cuts, plan.cuts[1:])) + (source[plan.shield:],)


def join_words(words, plan):
    h = plan.kappa - 1
    prefix = words[0][:-h] if h else words[0]
    return prefix + sum((word + (0,) for word in words[1:-1]), ()) + words[-1]


class ColorFloorEngine(ProfileEngine):
    def _plan(self, source):
        return floor_plan(source, self.charge)

    def _use_plan(self, source, plan):
        return plan is not None and plan.widths(len(source))[0] < len(source)

    def _leading_power(self, word, steps, plan):
        return self._power(word, steps)

    def _code(self, source):
        self.charge('floor_cache_guard_coordinates', len(source))
        if source in self.codes:
            return super()._code(source)
        plan = self._plan(source)
        if plan is None:
            return super()._code(source)
        self.charge('code_calls')
        assert self.lookup(self.codes, source, len(source), 'code') is None
        result = Shield(plan.shield)
        self.charge('floor_code_certificates')
        self.save(self.codes, source, result, len(source))
        return result

    def _power(self, source, steps):
        if not steps or not source:
            return super()._power(source, steps)
        key = (source, steps)
        if self.power_cache:
            self.charge('floor_cache_guard_coordinates', len(source) + 1)
            if key in self.powers:
                return super()._power(source, steps)
        plan = self._plan(source)
        if not self._use_plan(source, plan):
            return super()._power(source, steps)
        self.charge('power_calls')
        if self.power_cache:
            assert self.lookup(self.powers, key, len(source) + 1, 'power') is None
        self.depth += 1
        self.work['maximum_query_depth'] = max(self.work['maximum_query_depth'], self.depth)
        try:
            self.charge('floor_split_answers')
            self.charge('floor_level_' + str(plan.kappa) + '_answers')
            self.charge('floor_factor_coordinates', len(source))
            words = factor_words(source, plan)
            parts = (self._leading_power(words[0], steps, plan),) + tuple(
                self._power(word, steps) if word else None for word in words[1:])
            assert parts[0].visits == 0
            endpoints = tuple(part.state if part else () for part in parts)
            self.charge('floor_endpoint_coordinates', len(source))
            after = join_words(endpoints, plan)
            events = {}
            for k in self.labels(source):
                if k == 0:
                    events[k] = ()
                elif k == 1:
                    events[k] = (1,)
                elif k == 2:
                    code = (1, 2) if source[:2] == (2, 0) else (2, 3)
                    assert source[:2] in ((2, 0), (1, 1))
                    events[k] = tuple(t for t in code if t <= steps)
                else:
                    assert k >= plan.shield
                    events[k] = parts[-1].events[k - plan.shield] if parts[-1] else ()
            result = self.profile(source, after, steps,
                                  parts[-1].visits if parts[-1] else 0, events)
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            self.work['floor_split_clock'] += steps
            return result
        finally:
            self.depth -= 1


def count_with_color_floors(width, **options):
    natural(width, 'width', 1)
    engine = ColorFloorEngine(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            assert isinstance(part, Profile)
            state, clock, visits = part.state, clock + part.clock, visits + part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return dict(status='complete', width=width, period=clock,
                            terminal_visits=visits, epsilon=epsilon,
                            pulses=(1 + epsilon) * clock - width + 1,
                            work=dict(engine.work))
    except ProfileLimit as error:
        return dict(status=str(error), width=width, completed_elapsed=clock,
                    last_completed_state=state, work=dict(engine.work))
