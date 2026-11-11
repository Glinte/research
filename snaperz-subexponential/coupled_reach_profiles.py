"""First-reaching profiles through paid coupled kernels and deferred forests."""

from color_floor_profiles import factor_words, join_words
from coupled_profile_counter import CoupledFloorPlan, CoupledProfileEngine, SharedResetPowers
from deferred_reset_coupling import DeferredForest
from erasure_marginal_clock import natural
from erasure_profiles import ProfileEngine, ProfileLimit, catalan
from periodic_prefix_profiles import PeriodicFloorPlan
from reach_guard_profiles import ReachEnvelope, ReachProfileEngine, VacuumGuardEngine
from reset_coupling import deficit_factors


def support(state, charge):
    last = len(state)
    while last:
        charge('reach_support_coordinates')
        if state[last - 1]:
            break
        last -= 1
    return last


class ReachLedger:
    """Unordered existential observations: suffix minima recover first hits.

    Deferred child intervals arrive out of temporal order. An event (r,t)
    certifies all thresholds <=r at time t; duplicate coverage is harmless.
    """

    def __init__(self, owner, source):
        self.owner = owner
        self.start = support(source, owner.charge)
        self.held = len(source) + 1
        owner.charge('reach_ledger_coordinates', self.held)
        owner.hold(self.held)
        self.times = [None] * self.held
        self.times[self.start] = 0

    def record(self, position, time):
        self.owner.charge('reach_observation_records')
        assert 0 <= position < len(self.times) and time >= 0
        if self.times[position] is None or time < self.times[position]:
            self.times[position] = time

    def finish(self):
        self.owner.charge('reach_ledger_finish_coordinates', len(self.times))
        earliest, following = None, []
        for position in range(len(self.times) - 1, self.start, -1):
            time = self.times[position]
            if time is not None and (earliest is None or time < earliest):
                earliest = time
            if earliest is not None:
                following.append(earliest)
        times = tuple(reversed(following))
        assert all(t > 0 for t in times) and tuple(sorted(times)) == times
        return ReachEnvelope(self.start, times)

    def close(self):
        self.owner.active -= self.held
        self.held = 0


class ReachForest(DeferredForest):
    def __init__(self, owner, parts, offset, ledger):
        # Charge before creating the held forest so a capped __init__ leaks
        # no already held records when construction fails to return an object.
        owner.charge('reach_initial_tree_offsets', len(parts))
        super().__init__(owner, parts)
        self.ledger = ledger
        for tree in self.parts:
            tree.offset = offset
            offset += len(tree.state) + 1

    def current(self, tree, terminal):
        owner = self.owner
        owner.charge('deferred_materialization_checks')
        steps = self.time - tree.time
        assert steps >= 0
        if tree.state and steps:
            owner.charge('deferred_power_queries')
            owner.work['maximum_tail_query_width'] = max(owner.work['maximum_tail_query_width'], len(tree.state))
            owner.work['maximum_deferred_duration'] = max(owner.work['maximum_deferred_duration'], steps)
            result = owner.tail.power(tree.state, steps)
            # Birth support is either already present at global time zero or
            # inherited from consumed operands. New units on two empty trees
            # are handled explicitly by arrival(), after the actual sweep.
            for level, time in enumerate(result.reach.times, result.reach.start + 1):
                self.ledger.record(tree.offset + level, tree.time + time)
            if terminal:
                self.visits += result.visits
                owner.charge('deferred_terminal_intervals')
                owner.work['deferred_terminal_clock'] += steps
            tree.state = result.state
        elif terminal:
            owner.work['deferred_terminal_clock'] += steps
        tree.time = self.time
        return tree.state

    def replace_front(self, count, words):
        offset = self.parts[0].offset
        super().replace_front(count, words)
        self.owner.charge('reach_edited_tree_offsets', len(words))
        for i, tree in enumerate(self.parts):
            if i == len(words):
                break
            tree.offset = offset
            offset += len(tree.state) + 1

    def arrival(self):
        fresh_unit = not self.parts[0].state and not self.parts[1].state
        position = self.parts[0].offset + 1
        super().arrival()
        if fresh_unit:
            # The intermediate graft exists at time t, but its new singleton
            # belongs to the actual trajectory only after the t+1 sweep.
            self.ledger.record(position, self.time)


class SharedReachResetPowers(SharedResetPowers):
    def prefix_observations(self, ledger, trace, index, steps, elapsed, cut):
        """Inspect only the initial block until all prefix levels are reached.

        Later prefix visits cannot improve these first times. If the initial
        suffix is nonempty, all prefix levels were already reached at zero.
        """
        length = min(steps, len(trace.states)) if trace.pending is None else steps
        for time in range(1, length + 1):
            self.charge('reach_kernel_state_inspections')
            last = support(trace.endpoint(index, time), self.charge)
            ledger.record(last, elapsed + time)
            if last == cut:
                return True
        return False

    def power(self, source, steps):
        source = tuple(source)
        natural(steps, 'steps')
        self.charge('source_validation_coordinates', len(source))
        source = catalan(source, allow_empty=True)
        if len(source) < 2 or not steps:
            part = self.tail.power(source, steps)
            return dict(state=part.state, clock=steps, visits=part.visits, reach=part.reach)
        cut = min(self.prefix_width, len(source) - 1)
        ledger = ReachLedger(self, source)
        forest = None
        try:
            self.charge('initial_forest_coordinates', 2 * (len(source) - cut))
            forest = ReachForest(self, deficit_factors(source[cut:]), cut, ledger)
            left, remaining = source[:cut], steps
            prefix_done = ledger.start >= cut
            while remaining:
                self.charge('coupled_blocks')
                trace, index = self.kernel(left)
                self.work['quiet_cycle_answers'] += int(trace.pending is None)
                safe = remaining if trace.pending is None else min(remaining, index)
                if not prefix_done:
                    prefix_done = self.prefix_observations(ledger, trace, index, safe, forest.time, cut)
                forest.respond(trace, index, safe)
                left = trace.endpoint(index, safe)
                remaining -= safe
                self.work['quiet_clock'] += safe
                if not remaining:
                    break
                assert trace.pending is not None
                payload = forest.pull()
                self.charge('pull_endpoint_coordinates', len(left))
                left = trace.pending[:-1] + (1 + payload,)
                if not prefix_done:
                    ledger.record(cut, forest.time)
                    prefix_done = True
                remaining -= 1
                self.work['pulls'] += 1
                self.work['zero_payload_pulls'] += int(payload == 0)
            self.charge('final_endpoint_coordinates', len(source))
            tail = forest.finish()
            assert forest.time == steps and len(left) + len(tail) == len(source)
            return dict(state=left + tail, clock=steps, visits=forest.visits, reach=ledger.finish())
        finally:
            if forest is not None:
                forest.close()
            ledger.close()


class CoupledReachEngine(ReachProfileEngine, CoupledProfileEngine):
    def __init__(self, **options):
        super().__init__(**options)
        self.reset = SharedReachResetPowers(self)

    def _power(self, source, steps):
        self.probe_requests.append((source, steps))
        try:
            return self._floor_reach_power(source, steps)
        finally:
            self.probe_requests.pop()

    def _floor_reach_power(self, source, steps):
        if not steps or not source:
            return ProfileEngine._power(self, source, steps)
        key = source, steps
        if self.power_cache:
            self.charge('floor_cache_guard_coordinates', len(source) + 1)
            if key in self.powers:
                return ProfileEngine._power(self, source, steps)
        plan = self._plan(source)
        if not self._use_plan(source, plan):
            return ProfileEngine._power(self, source, steps)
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
            self.charge('floor_endpoint_coordinates', len(source))
            after = join_words(tuple(part.state if part else () for part in parts), plan)
            events = {}
            for k in self.labels(source):
                if k == 0:
                    events[k] = ()
                elif k == 1:
                    events[k] = (1,)
                elif k == 2:
                    times = (1, 2) if source[:2] == (2, 0) else (2, 3)
                    assert source[:2] in ((2, 0), (1, 1))
                    events[k] = tuple(t for t in times if t <= steps)
                else:
                    assert k >= plan.shield
                    events[k] = parts[-1].events[k - plan.shield] if parts[-1] else ()
            final, final_offset, offset = parts[0], 0, len(words[0]) - plan.kappa + 1
            for i in range(1, len(parts)):
                if parts[i] is not None:
                    final, final_offset = parts[i], offset
                offset += len(words[i]) + int(i < len(parts) - 1)
            self.charge('floor_reach_factor_references', len(parts))
            result = self.profile(source, after, steps, parts[-1].visits if parts[-1] else 0,
                                  events, self.shifted_reaches(len(source), final_offset, final))
            if self.power_cache:
                self.save(self.powers, key, result, len(source) + 1)
            self.work['floor_split_clock'] += steps
            return result
        finally:
            self.depth -= 1

    def _leading_power(self, word, steps, plan):
        if isinstance(plan, CoupledFloorPlan):
            self.charge('coupled_profile_answers')
            powered = self.coupled_observed_power(word, steps)
            after, reach = powered['state'], powered['reach']
            self.work['coupled_profile_clock'] += steps
        elif isinstance(plan, PeriodicFloorPlan):
            self.charge('prefix_periodic_power_answers')
            self.charge('prefix_periodic_endpoint_coordinates', len(word))
            after = plan.cycle[(plan.phase + steps) % len(plan.cycle)] + (0,) * (plan.kappa - 1)
            reach = self.initial_reaches(word)
            for time in range(1, min(steps, len(plan.cycle)) + 1):
                self.charge('prefix_reach_phase_inspections')
                state = plan.cycle[(plan.phase + time) % len(plan.cycle)]
                reach = self.merge_reaches(reach, self.initial_reaches(state), elapsed=time)
            self.work['prefix_periodic_power_clock'] += steps
        else:
            return self._power(word, steps)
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
        return self.profile(word, after, steps, 0, events, reach)

    def coupled_observed_power(self, word, steps):
        current, elapsed, retained, seen = word, 0, 0, {}
        reach = self.initial_reaches(word)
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
                reach = self.merge_reaches(reach, result['reach'], elapsed=elapsed)
                current, elapsed = result['state'], elapsed + duration
            return dict(state=current, reach=reach)
        finally:
            self.active_records -= retained


class GuardedCoupledReachEngine(VacuumGuardEngine, CoupledReachEngine):
    def __init__(self, **options):
        self.native_guard_remainder = 0
        super().__init__(**options)

    def _leading_power(self, word, steps, plan):
        # Native floor powers bypass macro(), so integrate the new guard at
        # the coupled replacement too. Earlier periodic certificates retain
        # priority. One guarded prefix is allowed per such power; evaluate
        # its remainder with the existing coupled engine, avoiding unbounded
        # same-width tail recursion on huge supplied horizons.
        duration = min(steps, self.guard_horizon)
        if (isinstance(plan, CoupledFloorPlan) and not self.native_guard_remainder
                and (self.nested_guards or not self.guard_depth)
                and len(word) >= self.guard_minimum_width and duration >= self.guard_minimum_horizon):
            self.charge('coupled_guard_attempts')
            choice = self.choose_guard(word)
            if choice is not None:
                part = self.guarded(word, *choice, duration)
                if part is not None:
                    self.work['coupled_guard_answers'] += 1
                    self.work['coupled_guard_clock'] += part.clock
                    if part.clock == steps:
                        return part
                    self.hold()
                    self.guard_depth += 1
                    self.native_guard_remainder += 1
                    try:
                        tail = self._power(part.state, steps - part.clock)
                        return self.compose(part, tail)
                    finally:
                        self.native_guard_remainder -= 1
                        self.guard_depth -= 1
                        self.active_records -= 1
        return super()._leading_power(word, steps, plan)


def count_with_coupled_reaches(width, guards=True, **options):
    natural(width, 'width', 1)
    if type(guards) is not bool:
        raise ValueError('Boolean guard policy required')
    engine = (GuardedCoupledReachEngine if guards else CoupledReachEngine)(**options)
    root = state = (width,) + (0,) * (width - 1)
    clock = visits = 0
    try:
        while True:
            part = engine.macro(state)
            state, clock, visits = part.state, clock + part.clock, visits + part.visits
            if state == root:
                epsilon = visits % 2 if width >= 2 else 0
                return dict(status='complete', width=width, period=clock, terminal_visits=visits,
                            epsilon=epsilon, pulses=(1 + epsilon) * clock - width + 1,
                            **engine.accounting())
    except ProfileLimit as error:
        return dict(status=str(error), width=width, completed_elapsed=clock,
                    last_completed_state=state, **engine.accounting())
