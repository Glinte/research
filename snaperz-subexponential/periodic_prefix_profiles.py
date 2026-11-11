"""Compile short silent surplus prefixes inside exact profile construction.

Every accepted prefix has a freshly checked closed ordinary cycle with
terminal zero. Failed/capped probes are paid and only reject this bounded
kernel search, never erodibility. The remainder uses ordinary Catalan
factors at first descending height crossings.
"""

from dataclasses import dataclass

from color_floor_profiles import ColorFloorEngine, FloorPlan
from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileLimit


@dataclass(frozen=True)
class PeriodicFloorPlan(FloorPlan):
    cycle: tuple
    phase: int


class PeriodicPrefixEngine(ColorFloorEngine):
    def __init__(self, prefix_width=12, prefix_period=64, minimum_horizon=128, **options):
        super().__init__(**options)
        natural(prefix_width, 'prefix_width')
        natural(prefix_period, 'prefix_period')
        natural(minimum_horizon, 'minimum_horizon', 1)
        self.prefix_width, self.prefix_period = prefix_width, prefix_period
        self.minimum_horizon = minimum_horizon
        self.prefix_memo = {}
        self.prefix_records = 0
        self.probe_requests = []

    def hold(self, amount=1):
        self.active_records += amount
        total = self.active_records + len(self.codes) + len(self.powers) + self.prefix_records
        if total > self.record_cap:
            self.active_records -= amount
            raise ProfileLimit('record_cap')
        self.work['peak_record_references'] = max(self.work['peak_record_references'], total)

    def _code(self, source):
        self.probe_requests.append(None)
        try:
            return super()._code(source)
        finally:
            self.probe_requests.pop()

    def _power(self, source, steps):
        self.probe_requests.append((source, steps))
        try:
            return super()._power(source, steps)
        finally:
            self.probe_requests.pop()

    def _retain_prefixes(self, trace, cycle=None):
        fresh = tuple((i, state) for i, state in enumerate(trace) if state not in self.prefix_memo)
        self.charge('prefix_memo_entries', len(fresh))
        self.charge('prefix_memo_key_coordinates', sum(len(state) for _, state in fresh))
        extra = len(fresh)
        if cycle is not None:
            self.charge('prefix_cycle_entries', len(cycle))
            self.charge('prefix_cycle_coordinates', sum(map(len, cycle)))
            extra += len(cycle) + 1
        self.hold(extra)
        self.active_records -= extra
        self.prefix_records += extra
        for i, state in fresh:
            self.prefix_memo[state] = (cycle, i) if cycle is not None else False

    def _probe(self, source):
        known = self.lookup(self.prefix_memo, source, len(source), 'prefix_probe')
        if known is not None:
            return known
        self.charge('prefix_constructions')
        current, trace, retained = source, [], 0
        try:
            for _ in range(self.prefix_period):
                self.hold()
                retained += 1
                trace.append(current)
                current = self.literal(current, 'prefix_certificate')
                self.charge('prefix_terminal_checks')
                if current[-1] != 0:
                    self.charge('prefix_leaking_probes')
                    break
                self.charge('prefix_return_coordinates', len(source))
                if current == source:
                    cycle = tuple(trace)
                    self._retain_prefixes(trace, cycle)
                    self.charge('prefix_closed_cycles')
                    return cycle, 0
                known = self.lookup(self.prefix_memo, current, len(current), 'prefix_probe')
                if known is False:
                    self.charge('prefix_rejected_continuations')
                    break
                assert known is None  # A fully stored cycle includes every preceding phase too.
            else:
                self.charge('prefix_period_caps')
            self._retain_prefixes(trace)
            return False
        finally:
            self.active_records -= retained

    def _plan(self, source):
        base = super()._plan(source)
        self.charge('prefix_plan_guards')
        request = self.probe_requests[-1] if self.probe_requests else None
        if (base is None or request is None or request[0] != source
                or request[1] < self.minimum_horizon or self.prefix_period == 0
                or base.widths(len(source))[0] < len(source)):
            return base
        mass = 0
        for k, value in enumerate(source[:min(self.prefix_width, base.shield - 1)], 1):
            mass += value
            self.charge('prefix_candidate_coordinates')
            if k < 4 or value != 0 or mass > 1 + (k - 1) * (k - 2) // 2:
                continue
            self.charge('prefix_candidate_copy_coordinates', k)
            certificate = self._probe(source[:k])
            if not certificate:
                continue
            cycle, phase = certificate
            surplus = mass - k
            assert surplus > 0
            cuts, height, target = [k], surplus, surplus - 1
            self.charge('prefix_factor_height_coordinates', len(source) - k)
            for end in range(k + 1, len(source) + 1):
                height += source[end - 1] - 1
                if height == target:
                    assert source[end - 1] == 0
                    cuts.append(end)
                    target -= 1
                    if target < 0:
                        break
            assert len(cuts) == surplus + 1
            plan = PeriodicFloorPlan(surplus + 1, tuple(cuts), cycle, phase)
            assert plan.shield == base.shield
            assert sum(plan.widths(len(source))) == len(source)
            return plan
        return base

    def _use_plan(self, source, plan):
        return isinstance(plan, PeriodicFloorPlan) or super()._use_plan(source, plan)

    def _leading_power(self, word, steps, plan):
        if not isinstance(plan, PeriodicFloorPlan):
            return super()._leading_power(word, steps, plan)
        self.charge('prefix_periodic_power_answers')
        self.charge('prefix_periodic_endpoint_coordinates', len(word))
        after = plan.cycle[(plan.phase + steps) % len(plan.cycle)] + (0,) * (plan.kappa - 1)
        assert len(after) == len(word)
        events = {}
        for k in self.labels(word):
            if k in (0, len(word)):
                events[k] = ()
            elif k == 1:
                events[k] = (1,) if steps else ()
            else:
                assert k == 2 and word[:2] in ((2, 0), (1, 1))
                times = (1, 2) if word[:2] == (2, 0) else (2, 3)
                events[k] = tuple(t for t in times if t <= steps)
        self.work['prefix_periodic_power_clock'] += steps
        return self.profile(word, after, steps, 0, events)


def count_with_periodic_prefixes(width, **options):
    natural(width, 'width', 1)
    engine = PeriodicPrefixEngine(**options)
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
