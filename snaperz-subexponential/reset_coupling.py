"""Paid exact powers by prefix reset kernels and deficient suffix factors.

Kernel clocks and unit arrivals are constructed from the left block.
Every pull reads the actual computed suffix head, including zero pulls.
The number of successive reset returns is not bounded here.
"""

from bisect import bisect_right
from collections import Counter
from dataclasses import dataclass

from completion_from_code import catalan
from erasure_marginal_clock import natural
from erasure_profiles import ProfileLimit
from periodic_prefix_profiles import PeriodicPrefixEngine
from snaperz import sweep


def deficit_factors(source):
    """Factor a suffix-capacity word into Catalan words separated by zeros."""
    source = tuple(source)
    mass = 0
    for width, value in enumerate(reversed(source), 1):
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer word required')
        mass += value
        if mass > width:
            raise ValueError('suffix-capacity inequality fails')
    height, minimum, start, parts = 0, 0, 0, []
    for i, value in enumerate(source):
        height += value - 1
        if height < minimum:
            assert value == 0 and height == minimum - 1
            parts.append(source[start:i])
            minimum, start = height, i + 1
    parts.append(source[start:])
    return tuple(parts)


@dataclass(frozen=True)
class KernelTrace:
    states: tuple
    outputs: tuple
    emissions: tuple
    pending: tuple | None
    loop_start: int | None

    def endpoint(self, index, steps):
        position = index + steps
        if position >= len(self.states):
            if self.loop_start is None:
                raise ValueError('power crosses the pending pull')
            position = self.loop_start + (position - self.loop_start) % (len(self.states) - self.loop_start)
        return self.states[position]


class ResetCoupledPowers:
    def __init__(self, prefix_width=12, sweep_cap=2_000_000,
                 operation_cap=300_000_000, record_cap=200_000,
                 tail_options=None):
        natural(prefix_width, 'prefix_width', 1)
        for value, name in ((sweep_cap, 'sweep_cap'), (operation_cap, 'operation_cap'),
                            (record_cap, 'record_cap')):
            natural(value, name)
        self.prefix_width = prefix_width
        self.sweep_cap, self.operation_cap, self.record_cap = sweep_cap, operation_cap, record_cap
        self.work, self.kernels = Counter(), {}
        self.records = self.active = 0
        options = dict(sweep_cap=sweep_cap, operation_cap=operation_cap, record_cap=record_cap)
        options.update(tail_options or {})
        self.tail = PeriodicPrefixEngine(**options)

    def charge(self, kind, amount=1):
        self.work[kind] += amount
        self.work['selected_operations'] += amount
        if self.work['selected_operations'] > self.operation_cap:
            raise ProfileLimit('reset_operation_cap')

    def hold(self, amount):
        if self.records + self.active + amount > self.record_cap:
            raise ProfileLimit('reset_record_cap')
        self.active += amount
        self.work['peak_record_references'] = max(self.work['peak_record_references'],
                                                 self.records + self.active)

    def kernel(self, source):
        self.charge('kernel_lookup_coordinates', len(source))
        known = self.kernels.get(source)
        if known is not None:
            self.charge('kernel_hits')
            return known
        self.charge('kernel_constructions')
        states, outputs, positions = [], [], {}
        current, pending, loop_start, retained = source, None, None, 0
        fresh = 0
        try:
            while True:
                self.charge('kernel_walk_lookup_coordinates', len(current))
                if current in positions:
                    loop_start = positions[current]
                    self.charge('kernel_quiet_cycles')
                    break
                known = self.kernels.get(current)
                if known is not None:
                    trace, index = known
                    if trace.loop_start is not None and index >= trace.loop_start:
                        tail_states = trace.states[index:] + trace.states[trace.loop_start:index]
                        tail_outputs = trace.outputs[index:] + trace.outputs[trace.loop_start:index]
                        loop_start = len(states)
                    else:
                        tail_states, tail_outputs = trace.states[index:], trace.outputs[index:]
                        if trace.loop_start is not None:
                            loop_start = len(states) + trace.loop_start - index
                    self.charge('kernel_join_references', 2 * len(tail_states))
                    self.hold(len(tail_states))
                    retained += len(tail_states)
                    states.extend(tail_states)
                    outputs.extend(tail_outputs)
                    pending = trace.pending
                    self.charge('kernel_known_continuations')
                    break
                self.hold(1)
                retained += 1
                positions[current] = len(states)
                states.append(current)
                fresh += 1
                if self.work['kernel_sweeps'] >= self.sweep_cap:
                    raise ProfileLimit('reset_sweep_cap')
                self.charge('kernel_sweeps')
                self.charge('kernel_gates', max(0, len(current) - 1))
                after = sweep(current)
                self.charge('kernel_terminal_tests')
                if after[-1] == 1:
                    outputs.append(None)
                    pending = after
                    break
                output = int(after[-1] >= 2)
                outputs.append(output)
                self.charge('kernel_endpoint_coordinates', len(current))
                current = after[:-1] + (after[-1] - output,)
            self.charge('kernel_trace_scan', len(states))
            emissions = tuple(i + 1 for i, output in enumerate(outputs) if output == 1)
            trace = KernelTrace(tuple(states), tuple(outputs), emissions, pending, loop_start)
            self.charge('kernel_stored_trace_references', 2 * len(states) + len(emissions) + 1)
            self.charge('kernel_memo_entries', fresh)
            self.charge('kernel_memo_coordinates', fresh * len(source))
            extra = fresh + 2 * len(states) + len(emissions) + 1
            self.hold(extra)
            self.active -= extra
            self.records += extra
            for index in range(fresh):
                assert states[index] not in self.kernels
                self.kernels[states[index]] = trace, index
            return self.kernels[source]
        finally:
            self.active -= retained

    def forest_power(self, parts, steps):
        self.charge('forest_power_calls')
        if not steps:
            return parts, 0
        self.charge('forest_component_references', len(parts))
        endpoints, visits = [], 0
        for part in parts:
            if part:
                result = self.tail.power(part, steps)
                endpoints.append(result.state)
                visits = result.visits
            else:
                endpoints.append(())
                visits = 0
        return tuple(endpoints), visits

    def forest_arrival(self, parts):
        assert len(parts) >= 2
        merged = parts[0] + (0,) + parts[1]
        self.charge('forest_graft_coordinates', 2 * len(merged))
        merged = (merged[0] + 1,) + merged[1:]
        self.charge('forest_graft_references', len(parts) - 1)
        return self.forest_power((merged,) + parts[2:], 1)

    def forest_pull(self, parts):
        payload = parts[0][0] if parts[0] else 0
        if payload:
            first = (0,) + parts[0][1:]
            self.charge('forest_ungraft_coordinates', 3 * len(first))
            children = deficit_factors(first)
            assert len(children) == payload + 1
            self.charge('forest_ungraft_references', len(children) + len(parts) - 1)
            parts = children + parts[1:]
        after, visits = self.forest_power(parts, 1)
        return payload, after, visits

    def quiet_response(self, parts, trace, index, steps):
        """Respond to all zero/unit inputs before a pull, retaining time."""
        first = bisect_right(trace.emissions, index)
        last = bisect_right(trace.emissions, index + steps)
        self.charge('emission_searches', 2 * (len(trace.emissions).bit_length() + 1))
        state, visits, elapsed = parts, 0, 0
        for emission in trace.emissions[first:last]:
            time = emission - index
            state, count = self.forest_power(state, time - elapsed - 1)
            visits += count
            state, count = self.forest_arrival(state)
            visits += count
            elapsed = time
            self.work['unit_arrivals'] += 1
        state, count = self.forest_power(state, steps - elapsed)
        return state, visits + count

    def power(self, source, steps):
        """Exact endpoint and POST-sweep terminal-one count on a Catalan input."""
        source = tuple(source)
        natural(steps, 'steps')
        self.charge('source_validation_coordinates', len(source))
        if not catalan(source):
            raise ValueError('Catalan source required')
        if len(source) < 2 or not steps:
            result = self.tail.power(source, steps)
            return dict(state=result.state, clock=steps, visits=result.visits)
        cut = min(self.prefix_width, len(source) - 1)
        self.charge('initial_forest_coordinates', 2 * (len(source) - cut))
        left, right, remaining, visits = source[:cut], deficit_factors(source[cut:]), steps, 0
        while remaining:
            self.charge('coupled_blocks')
            trace, index = self.kernel(left)
            safe = remaining if trace.pending is None else min(remaining, len(trace.states) - index - 1)
            right, count = self.quiet_response(right, trace, index, safe)
            visits += count
            left = trace.endpoint(index, safe)
            remaining -= safe
            self.work['quiet_clock'] += safe
            if not remaining:
                break
            assert trace.pending is not None
            payload, right, count = self.forest_pull(right)
            self.charge('pull_endpoint_coordinates', len(left))
            left = trace.pending[:-1] + (1 + payload,)
            visits += count
            remaining -= 1
            self.work['pulls'] += 1
            self.work['zero_payload_pulls'] += int(payload == 0)
        self.charge('final_endpoint_coordinates', len(source))
        tail = tuple(value for i, part in enumerate(right)
                     for value in ((0,) if i else ()) + part)
        assert len(left) + len(tail) == len(source)
        return dict(state=left + tail, clock=steps, visits=visits)

    def statistics(self):
        return dict(constructor=dict(self.work), tail=dict(self.tail.work),
                    total_selected_operations=self.work['selected_operations'] + self.tail.work['selected_operations'],
                    total_gates=self.work['kernel_gates'] + self.tail.work['literal_gates'],
                    kernel_entries=len(self.kernels), retained_kernel_records=self.records,
                    caps_are_separate_for_constructor_and_tail=True)
