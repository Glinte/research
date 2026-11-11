"""Experimental exact counting in erasure-event coordinates.

Construction and every literal auxiliary update are charged. The cache
contains states actually constructed, plus proved root-cone/all-one/U_n
controls; no sweep power is supplied for free.
"""

from bisect import bisect_right
from dataclasses import dataclass
import time

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


class CodeLimit(Exception):
    pass


def erase_with_bit(state):
    if not state:
        return (), 0
    after = sweep(state)
    bit = int(after[-1] == 1)
    return (after[:-1] if bit else after), bit


def shifted_code(code, elapsed):
    i = bisect_right(code, elapsed)
    return tuple(t-elapsed for t in code[i:])


@dataclass
class Work:
    literal_queue_steps: int = 0
    literal_queue_gates: int = 0
    cached_queue_steps: int = 0
    inverse_constructor_gates: int = 0
    code_coordinates_written: int = 0
    known_code_jumps: int = 0
    known_code_time_skipped: int = 0
    discovered_cycle_jumps: int = 0
    discovered_cycle_time_skipped: int = 0
    insertions: int = 0
    code_actions: int = 0
    s_run_sweeps: int = 0
    rs_run_sweeps: int = 0
    prefix_cycle_jumps: int = 0
    prefix_cycle_sweeps: int = 0


class CodeOracle:
    def __init__(self, width, max_queue_steps=1000000, use_shortcuts=True):
        self.width, self.max_queue_steps = width, max_queue_steps
        self.use_shortcuts = use_shortcuts
        self.work = Work()
        self.codes, self.states = {(): ()}, {(): ()}
        self.edges, self.ones = {}, [()]
        self.universal = [()]
        for n in range(1, width+1):
            state = inverse_sweep(self.universal[-1] + (1,))
            self.work.inverse_constructor_gates += n-1
            self.universal.append(state)
            if use_shortcuts:
                self.register(state, tuple(range(1, n+1)))
        if use_shortcuts:
            self.register((1,), (1,))
        for n in range(1, width):
            code = self.insert_one(self.ones[-1])
            self.ones.append(code)
            if use_shortcuts:
                self.register((1,)*n, code)
                root_width = n+1
                root_code = (n,) + tuple(n+t for t in code)
                for phase in range(root_width-1):
                    state = (root_width-phase,) + (1,)*phase + (0,)*(root_width-phase-1)
                    self.register(state, tuple(t-phase for t in root_code))
        self.constructor_work = dict(vars(self.work))

    def register(self, state, code):
        state, code = tuple(state), tuple(code)
        assert len(state) == len(code)
        assert state not in self.codes or self.codes[state] == code
        assert code not in self.states or self.states[code] == state
        if state not in self.codes:
            self.work.code_coordinates_written += len(code)
        self.codes[state], self.states[code] = code, state

    def step(self, state):
        if self.use_shortcuts and state in self.edges:
            self.work.cached_queue_steps += 1
            return self.edges[state]
        if self.work.literal_queue_steps >= self.max_queue_steps:
            raise CodeLimit("literal auxiliary-step budget exhausted")
        result = erase_with_bit(state)
        self.work.literal_queue_steps += 1
        self.work.literal_queue_gates += max(0, len(state)-1)
        if self.use_shortcuts:
            self.edges[state] = result
        return result

    def drain(self, state):
        """Unforced erasure; memoize only after reaching a known emptying state."""
        path, seen = [], set()
        while state and (not self.use_shortcuts or state not in self.codes):
            if state in seen:
                raise ValueError("the supplied driver left a nonerodible auxiliary state")
            seen.add(state)
            after, bit = self.step(state)
            path.append((state, bit))
            state = after
        code = self.codes[state] if self.use_shortcuts else ()
        if self.use_shortcuts and code:
            self.work.known_code_jumps += 1
            self.work.known_code_time_skipped += code[-1]
        for old, bit in reversed(path):
            code = ((1,) if bit else ()) + tuple(t+1 for t in code)
            self.work.code_coordinates_written += len(code)
            if self.use_shortcuts:
                self.register(old, code)
        return code

    def insert_one(self, driver, trace=None):
        """C(y || 1) from the valid deletion-time code C(y)."""
        driver = tuple(driver)
        self.work.insertions += 1
        queue, clock, index, output = (1,), 0, 0, []
        while queue:
            if index == len(driver):
                tail = self.drain(queue)
                output.extend(clock+t for t in tail)
                self.work.code_coordinates_written += len(tail)
                break
            gap = driver[index]-clock-1
            if gap < 0:
                raise ValueError("strictly increasing positive driver times required")
            seen = {}
            while gap and queue:
                if self.use_shortcuts and queue in self.codes:
                    code = self.codes[queue]
                    elapsed = min(gap, code[-1])
                    residual = shifted_code(code, elapsed)
                    target = self.states.get(residual)
                    if target is not None:
                        count = bisect_right(code, elapsed)
                        output.extend(clock+t for t in code[:count])
                        self.work.code_coordinates_written += count + len(residual)
                        self.work.known_code_jumps += 1
                        self.work.known_code_time_skipped += elapsed
                        clock += elapsed
                        gap -= elapsed
                        queue = target
                        continue
                if self.use_shortcuts and queue in seen:
                    period = clock-seen[queue]
                    skipped = gap//period*period
                    if skipped:
                        self.work.discovered_cycle_jumps += 1
                        self.work.discovered_cycle_time_skipped += skipped
                        clock += skipped
                        gap -= skipped
                        continue
                seen.setdefault(queue, clock)
                queue, bit = self.step(queue)
                clock += 1
                gap -= 1
                if bit:
                    output.append(clock)
                if trace is not None:
                    trace.append((clock, 0, queue, bit))
            if not queue:
                output.extend(driver[index:])
                self.work.code_coordinates_written += len(driver)-index
                break
            queue, bit = self.step((1,) + queue)
            clock += 1
            assert clock == driver[index]
            index += 1
            if bit:
                output.append(clock)
            if trace is not None:
                trace.append((clock, 1, queue, bit))
        assert len(output) == len(driver)+1
        return tuple(output)

    def statistics(self):
        return {**vars(self.work), "known_code_states": len(self.codes),
                "stored_erasure_edges": len(self.edges),
                "largest_known_code_time": max((c[-1] for c in self.codes.values() if c), default=0)}


def code_count(width, max_queue_steps=1000000, max_actions=1000000,
               use_shortcuts=True, batch_runs=True, prefix_width=0):
    started = time.monotonic()
    if prefix_width:
        from deletion_prefix_cycles import PrefixCycles
        prefix_cycles = PrefixCycles(min(prefix_width, width-1))
    else:
        prefix_cycles = None
    oracle = CodeOracle(width, max_queue_steps, use_shortcuts)
    initial = tuple(range(1, width+1))
    code, clock, segments = initial, 0, []
    while not clock or code != initial:
        if oracle.work.code_actions >= max_actions:
            raise CodeLimit("closed-code action budget exhausted")
        oracle.work.code_actions += 1
        jump = prefix_cycles.best_jump(code) if prefix_cycles is not None else None
        if jump is not None:
            k, elapsed = jump["width"], jump["elapsed"]
            code = code[:k] + tuple(t-elapsed for t in code[k:])
            oracle.work.prefix_cycle_jumps += 1
            oracle.work.prefix_cycle_sweeps += elapsed
            terminal = jump["terminal_bits"], jump["phase"]
        elif code[0] > 1:
            elapsed = code[0]-1 if batch_runs else 1
            code = tuple(t-elapsed for t in code)
            oracle.work.s_run_sweeps += elapsed
            terminal = 0
        elif batch_runs and width > 1 and code[1] > 2:
            elapsed = code[1]-2
            code = (1,) + tuple(t-elapsed for t in code[1:])
            oracle.work.rs_run_sweeps += elapsed
            terminal = 1
        else:
            driver = tuple(t-1 for t in code[1:])
            code = oracle.insert_one(driver)
            elapsed, terminal = 1, 1
        oracle.work.code_coordinates_written += len(code)
        segments.append((clock+1, clock+elapsed, terminal))
        clock += elapsed
    epsilon = 0
    if clock % 2 == 0:
        # U_n=A_n^(-n) R_n, so the physical midpoint has this phase.
        target = (width + clock//2) % clock or clock
        left, _, payload = next(segment for segment in segments if segment[0] <= target <= segment[1])
        epsilon = payload if isinstance(payload, int) else payload[0][(payload[1]+target-left) % len(payload[0])]
    return {"width": width, "period": clock, "epsilon": epsilon,
            "pulses": (1+epsilon)*clock-width+1,
            "constructor_work": oracle.constructor_work, "work": oracle.statistics(),
            "prefix_catalogue_work": prefix_cycles.work if prefix_cycles is not None else None,
            "stored_clock_segments": len(segments),
            "seconds": time.monotonic()-started}
