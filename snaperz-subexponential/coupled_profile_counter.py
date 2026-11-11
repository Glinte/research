"""Use deferred reset powers inside complete native shield profiles.

The native positive-color floor supplies every initial marker history.
Only the endpoint needs the coupled evaluator. Prefix kernels, forest
records, ordinary child profiles and caches share the outer budgets.
"""

from dataclasses import dataclass

from color_floor_profiles import FloorPlan
from deferred_reset_coupling import DeferredResetPowers
from erasure_marginal_clock import natural
from erasure_profiles import Profile, ProfileLimit
from periodic_prefix_profiles import PeriodicFloorPlan, PeriodicPrefixEngine


@dataclass(frozen=True)
class CoupledFloorPlan(FloorPlan):
    pass


class SharedResetPowers(DeferredResetPowers):
    def __init__(self, owner):
        self.owner = owner
        super().__init__(sweep_cap=owner.sweep_cap, operation_cap=owner.operation_cap,
                         record_cap=owner.record_cap)
        # Child widths are strictly smaller. Reuse the actual outer profile
        # engine and caches, not a separately budgeted secondary engine.
        self.tail = owner

    def charge(self, kind, amount=1):
        if kind == 'kernel_sweeps' and self.owner.sweeps_used() + amount > self.owner.sweep_cap:
            raise ProfileLimit('shared_sweep_cap')
        self.work[kind] += amount
        self.work['selected_operations'] += amount
        self.owner.charge('reset_' + kind, amount)

    def hold(self, amount):
        self.owner.check_records(amount)
        self.active += amount
        self.owner.observe_records()


class CoupledProfileEngine(PeriodicPrefixEngine):
    def __init__(self, coupled_minimum_width=12, coupled_minimum_horizon=128,
                 coupled_block_horizon=1024, kernel_cache='query', **options):
        natural(coupled_minimum_width, 'coupled_minimum_width', 2)
        natural(coupled_minimum_horizon, 'coupled_minimum_horizon', 1)
        natural(coupled_block_horizon, 'coupled_block_horizon', 1)
        if kernel_cache not in ('query', 'persistent'):
            raise ValueError('kernel cache must be query or persistent')
        super().__init__(**options)
        self.coupled_minimum_width = coupled_minimum_width
        self.coupled_minimum_horizon = coupled_minimum_horizon
        self.coupled_block_horizon = coupled_block_horizon
        self.kernel_cache = kernel_cache
        self.reset = SharedResetPowers(self)

    def release_kernels(self, enforce_cap=True):
        if self.kernel_cache == 'persistent' or self.reset.active:
            return
        released, entries = self.reset.records, len(self.reset.kernels)
        self.reset.kernels.clear()
        self.reset.records = 0
        self.work['released_kernel_entries'] += entries
        # Cleanup must finish even after a cap. Charge it in either case;
        # preserve the original exception on an already interrupted query.
        self.work['kernel_release_references'] += released
        self.work['selected_operations'] += released
        if enforce_cap and self.work['selected_operations'] > self.operation_cap:
            raise ProfileLimit('operation_cap')

    def records_used(self):
        return (self.active_records + len(self.codes) + len(self.powers) + self.prefix_records
                + self.reset.records + self.reset.active)

    def check_records(self, amount):
        if self.records_used() + amount > self.record_cap:
            raise ProfileLimit('shared_record_cap')

    def observe_records(self):
        self.work['peak_record_references'] = max(
            self.work['peak_record_references'], self.records_used())

    def hold(self, amount=1):
        self.check_records(amount)
        self.active_records += amount
        self.observe_records()

    def sweeps_used(self):
        return self.work['literal_sweeps'] + self.reset.work['kernel_sweeps']

    def literal(self, state, kind='scalar'):
        if self.sweeps_used() >= self.sweep_cap:
            raise ProfileLimit('shared_sweep_cap')
        return super().literal(state, kind)

    def _plan(self, source):
        plan = super()._plan(source)
        self.charge('coupled_plan_guards')
        request = self.probe_requests[-1] if self.probe_requests else None
        if (plan is None or isinstance(plan, PeriodicFloorPlan)
                or plan.widths(len(source))[0] < len(source)
                or len(source) < self.coupled_minimum_width
                or request is None or request[0] != source
                or request[1] < self.coupled_minimum_horizon):
            return plan
        assert plan.shield == len(source)
        return CoupledFloorPlan(plan.kappa, plan.cuts)

    def _use_plan(self, source, plan):
        return isinstance(plan, CoupledFloorPlan) or super()._use_plan(source, plan)

    def _leading_power(self, word, steps, plan):
        if not isinstance(plan, CoupledFloorPlan):
            return super()._leading_power(word, steps, plan)
        self.charge('coupled_profile_answers')
        after = self.coupled_endpoint(word, steps)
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
        self.work['coupled_profile_clock'] += steps
        return self.profile(word, after, steps, 0, events)

    def coupled_endpoint(self, word, steps):
        """Retain ordinary loop skipping on large requested horizons.

        A repeated block endpoint certifies a return, not its primitivity.
        Native shield observations are zero; marker events are supplied
        separately by the floor theorem.
        """
        current, elapsed, retained, seen = word, 0, 0, {}
        try:
            while elapsed < steps:
                self.charge('coupled_endpoint_lookup_coordinates', len(current))
                if current in seen:
                    period = elapsed - seen[current]
                    assert period > 0
                    copies = (steps - elapsed) // period
                    self.charge('coupled_endpoint_loop_tests')
                    if copies:
                        elapsed += copies * period
                        self.work['coupled_endpoint_loop_clock'] += copies * period
                        if elapsed == steps:
                            break
                else:
                    self.hold()
                    retained += 1
                    seen[current] = elapsed
                    self.charge('coupled_endpoint_stored_coordinates', len(current))
                duration = min(steps - elapsed, self.coupled_block_horizon)
                self.reset.prefix_width = max(1, len(current) // 2)
                self.reset.sweep_cap = self.sweep_cap
                self.charge('coupled_endpoint_blocks')
                try:
                    result = self.reset.power(current, duration)
                except ProfileLimit:
                    self.release_kernels(enforce_cap=False)
                    raise
                self.release_kernels()
                assert result['clock'] == duration and result['visits'] == 0
                current = result['state']
                elapsed += duration
            return current
        finally:
            self.active_records -= retained

    def accounting(self):
        assert self.active_records == self.reset.active == self.depth == 0
        assert not self.probe_requests
        return dict(work=dict(self.work), reset_work=dict(self.reset.work),
                    total_sweeps=self.sweeps_used(),
                    total_gates=self.work['literal_gates'] + self.reset.work['kernel_gates'],
                    kernel_entries=len(self.reset.kernels),
                    retained_kernel_records=self.reset.records,
                    retained_records=self.records_used(), caps_shared=True,
                    kernel_cache=self.kernel_cache)


def count_with_coupled_profiles(width, **options):
    natural(width, 'width', 1)
    engine = CoupledProfileEngine(**options)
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
                            **engine.accounting())
    except ProfileLimit as error:
        return dict(status=str(error), width=width, completed_elapsed=clock,
                    last_completed_state=state, **engine.accounting())
