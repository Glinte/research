"""Lazy, horizon-aware deletion-code experiment.

Only proved small controls are initialized eagerly. Event requests retain
their physical horizon so an absent early input need not force a distant
next deletion. The interpreter uses an explicit dependency stack.
"""

from dataclasses import dataclass
import time

from deletion_code_counter import CodeLimit, CodeOracle, erase_with_bit, shifted_code
from deletion_prefix_cycles import PrefixCycles


@dataclass
class Need:
    stream: object
    index: int
    deadline: object = None


@dataclass
class Event:
    time: int


@dataclass
class Through:
    time: int


@dataclass
class Tail:
    stream: object
    start: int = 0
    shift: int = 0


class Node:
    def __init__(self, length, prefix=(), alias=None, consecutive=None):
        self.length = length
        self.events = list(prefix)
        self.alias = alias
        self.consecutive = consecutive
        self.through = self.events[-1] if self.events else 0
        self.generator = self.pending = self.incoming = None
        self.has_incoming = False
        self.demand = None


class CycleMemory(dict):
    """Charge transient cycle histories, including suspended generators."""

    def __init__(self, metrics):
        super().__init__()
        self.metrics, self.coordinates = metrics, 0

    def setdefault(self, state, clock):
        if state not in self:
            self[state] = clock
            self.coordinates += len(state)
            for field, amount in (("cycle_states", 1), ("cycle_coordinates", len(state))):
                self.metrics[field+"_written"] += amount
                self.metrics["live_"+field] += amount
                self.metrics["peak_"+field] = max(self.metrics["peak_"+field], self.metrics["live_"+field])
        return self[state]

    def clear(self):
        self.metrics["live_cycle_states"] -= len(self)
        self.metrics["live_cycle_coordinates"] -= self.coordinates
        self.coordinates = 0
        super().clear()


class LazyCodes:
    def __init__(self, width, max_queue_steps=1000000, cache_edges=False,
                 bounded_queries=True, split_eroders=False, split_queues=False):
        self.oracle = CodeOracle(width, max_queue_steps=max_queue_steps)
        self.cache_edges, self.bounded_queries = cache_edges, bounded_queries
        self.split_eroders = split_eroders
        self.split_queues = split_queues
        self.nodes, self.eroders, self.known = [], {}, {}
        self.eroder_work = {}
        self.metrics = {"requests": 0, "node_resumes": 0, "max_dependency_depth": 0,
                        "watermarks": 0, "event_emissions": 0, "literal_coordinates": 0,
                        "views": 0, "insertions": 0, "complete_driver_shortcuts": 0,
                        "alias_links_followed": 0, "balanced_splits": 0,
                        "balance_coordinates_inspected": 0, "driven_queues": 0,
                        "driven_splits": 0}
        self.metrics.update({prefix+field: 0 for field in ("cycle_states", "cycle_coordinates")
                             for prefix in ("live_", "peak_")})
        self.metrics.update(cycle_states_written=0, cycle_coordinates_written=0)
        self.empty = self.literal(())

    def node(self, length, prefix=(), alias=None, consecutive=None):
        result = Node(length, prefix, alias, consecutive)
        self.nodes.append(result)
        self.metrics["literal_coordinates"] += len(prefix)
        return result

    def literal(self, code):
        code = tuple(code)
        consecutive = code[0] if code and all(v == code[0]+i for i, v in enumerate(code)) else None
        return self.node(len(code), code, consecutive=consecutive)

    def view(self, source, start=0, shift=0):
        length = source.length-start
        if not length:
            return self.empty
        consecutive = None if source.consecutive is None else source.consecutive+start+shift
        while source.alias is not None and start >= len(source.events):
            alias = source.alias
            self.metrics["alias_links_followed"] += 1
            start = alias.start+start-len(source.events)
            shift += alias.shift
            source = alias.stream
        self.metrics["views"] += 1
        return self.node(length, alias=Tail(source, start, shift), consecutive=consecutive)

    def joined(self, prefix, tail):
        prefix = tuple(prefix)
        consecutive = None
        if prefix and all(v == prefix[0]+i for i, v in enumerate(prefix)):
            if not tail.length or tail.consecutive == prefix[-1]+1:
                consecutive = prefix[0]
        return self.node(len(prefix)+tail.length, prefix, Tail(tail), consecutive)

    def _resolve(self, source, index):
        shift = 0
        while True:
            if index < len(source.events) or source.alias is None:
                return source, index, shift
            alias = source.alias
            # Flatten only when the entire aliased suffix lies beyond the
            # next node's explicit prefix. This preserves every index, not
            # just the currently requested one.
            while alias.stream.alias is not None and alias.start >= len(alias.stream.events):
                following = alias.stream.alias
                self.metrics["alias_links_followed"] += 1
                alias = Tail(following.stream,
                             following.start+alias.start-len(alias.stream.events),
                             alias.shift+following.shift)
                source.alias = alias
            self.metrics["alias_links_followed"] += 1
            index = alias.start+index-len(source.events)
            shift += alias.shift
            source = alias.stream

    def request(self, stream, index, deadline=None):
        if not 0 <= index < stream.length:
            raise IndexError(index)
        self.metrics["requests"] += 1
        # A completed child request sends (known next event or None,
        # certified no-unreported-event horizon) to its waiting generator.
        stack = [(Need(stream, index, deadline), None)]
        while stack:
            self.metrics["max_dependency_depth"] = max(self.metrics["max_dependency_depth"], len(stack))
            request, waiter = stack[-1]
            node, i, shift = self._resolve(request.stream, request.index)
            local_deadline = None if request.deadline is None else request.deadline-shift
            response = None
            if i < len(node.events):
                response = node.events[i]+shift, max(node.through, node.events[i])+shift
            elif local_deadline is not None and node.through >= local_deadline:
                response = None, node.through+shift
            if response is not None:
                stack.pop()
                if waiter is None:
                    return response
                waiter.pending, waiter.incoming, waiter.has_incoming = None, response, True
                continue
            node.demand = local_deadline
            if node.pending is not None:
                stack.append((node.pending, node))
                self.metrics["requests"] += 1
                continue
            assert node.generator is not None, (i, node.length, node.events)
            self.metrics["node_resumes"] += 1
            if node.has_incoming:
                token = node.generator.send(node.incoming)
                node.has_incoming, node.incoming = False, None
            else:
                token = next(node.generator)
            if isinstance(token, Need):
                node.pending = token
            elif isinstance(token, Event):
                assert not node.events or token.time > node.events[-1]
                node.events.append(token.time)
                node.through = max(node.through, token.time)
                self.metrics["event_emissions"] += 1
                if len(node.events) == node.length:
                    node.generator.close()
                    node.generator = None
            elif isinstance(token, Through):
                node.through = max(node.through, token.time)
                self.metrics["watermarks"] += 1
            elif isinstance(token, Tail):
                assert node.length-len(node.events) == token.stream.length-token.start
                node.alias = token
                node.generator.close()
                node.generator = None
            else:
                raise AssertionError(token)

    def event(self, stream, index):
        value, _ = self.request(stream, index)
        assert value is not None
        return value

    def step(self, state):
        work = self.oracle.work
        if state in self.oracle.edges:
            work.cached_queue_steps += 1
            return self.oracle.edges[state]
        if work.literal_queue_steps >= self.oracle.max_queue_steps:
            raise CodeLimit("lazy auxiliary-step budget exhausted")
        result = erase_with_bit(state)
        work.literal_queue_steps += 1
        work.literal_queue_gates += max(0, len(state)-1)
        if self.cache_edges:
            self.oracle.edges[state] = result
        return result

    def erode(self, state):
        if not state:
            return self.empty
        if state in self.oracle.codes:
            if state not in self.known:
                self.known[state] = self.literal(self.oracle.codes[state])
            return self.known[state]
        if state not in self.eroders:
            node = self.node(len(state))
            record = {"literal_steps": 0, "literal_gates": 0,
                      "elapsed_prefix": 0, "resolved_by": "pending"}
            self.eroder_work[state] = record
            node.generator = self._erode(state, record)
            self.eroders[state] = node
        return self.eroders[state]

    def balanced_cut(self, state):
        cuts, total = [], 0
        for k, value in enumerate(state[:-1], 1):
            total += value
            if total == k:
                cuts.append(k)
        self.metrics["balance_coordinates_inspected"] += len(state)-1
        return min(cuts, key=lambda k: abs(2*k-len(state))) if cuts else None

    def _erode(self, state, record):
        clock = 0
        while state:
            if state in self.oracle.codes:
                record["resolved_by"] = "known_code"
                yield Tail(self.erode(state), shift=clock)
                return
            if self.split_eroders:
                k = self.balanced_cut(state)
                if k is not None:
                    self.metrics["balanced_splits"] += 1
                    record["resolved_by"] = "balanced_split"
                    yield Tail(self.drive(self.erode(state[:k]), state[k:]), shift=clock)
                    return
            before, gates = self.oracle.work.literal_queue_steps, max(0, len(state)-1)
            state, bit = self.step(state)
            literal = self.oracle.work.literal_queue_steps-before
            record["literal_steps"] += literal
            record["literal_gates"] += literal*gates
            clock += 1
            record["elapsed_prefix"] = clock
            if bit:
                record["resolved_by"] = "event"
                yield Event(clock)
                if state:
                    yield Tail(self.erode(state), shift=clock)
                return
            yield Through(clock)

    def insert(self, driver):
        self.metrics["insertions"] += 1
        if not driver.length:
            return self.literal((1,))
        if driver.consecutive == 1:
            m = driver.length
            # P(R^m)=S^m C(R_(m+1)); the root-cone identity supplies
            # its events from the already charged D_m constructor.
            self.metrics["complete_driver_shortcuts"] += 1
            return self.literal((2*m,) + tuple(2*m+t for t in self.oracle.ones[m]))
        return self.drive(driver, (1,))

    def drive(self, driver, initial):
        if not initial:
            return driver
        self.metrics["driven_queues"] += 1
        node = self.node(driver.length+len(initial))
        node.generator = self._drive(node, driver, initial)
        return node

    def _drive(self, node, driver, initial):
        seen = CycleMemory(self.metrics)
        try:
            yield from self._drive_steps(node, driver, initial, seen)
        finally:
            seen.clear()

    def _drive_steps(self, node, driver, initial, seen):
        queue, clock, index = initial, 0, 0
        while queue:
            if index == driver.length:
                yield Tail(self.erode(queue), shift=clock)
                return
            if self.split_queues:
                k = self.balanced_cut(queue)
                if k is not None:
                    self.metrics["driven_splits"] += 1
                    remaining = self.view(driver, index, -clock)
                    left = self.drive(remaining, queue[:k])
                    yield Tail(self.drive(left, queue[k:]), shift=clock)
                    return
            code = self.oracle.codes.get(queue)
            next_deletion = code[0] if code is not None else 1
            horizon = clock+next_deletion
            if node.demand is not None:
                horizon = min(horizon, node.demand)
            deadline = horizon if self.bounded_queries else None
            if queue in seen and self.bounded_queries:
                # A repeated state without an intervening arrival certifies
                # no deletion until the next arrival. Query the whole current
                # demand horizon, then jump through that discovered cycle.
                deadline = node.demand
            arrival, through = yield Need(driver, index, deadline)
            gap = (arrival-1 if arrival is not None else through)-clock
            assert gap >= 0
            if gap:
                if code is not None:
                    elapsed = min(gap, code[0])
                    residual = shifted_code(code, elapsed)
                    target = self.oracle.states.get(residual)
                    if target is not None:
                        queue = target
                        clock += elapsed
                        self.oracle.work.known_code_jumps += 1
                        self.oracle.work.known_code_time_skipped += elapsed
                        if elapsed == code[0]:
                            yield Event(clock)
                        else:
                            yield Through(clock)
                        continue
                if queue in seen:
                    period = clock-seen[queue]
                    skipped = gap//period*period
                    if skipped:
                        clock += skipped
                        self.oracle.work.discovered_cycle_jumps += 1
                        self.oracle.work.discovered_cycle_time_skipped += skipped
                        yield Through(clock)
                        continue
                seen.setdefault(queue, clock)
                queue, bit = self.step(queue)
                clock += 1
                yield Event(clock) if bit else Through(clock)
                continue
            assert arrival == clock+1
            seen.clear()
            queue, bit = self.step((1,)+queue)
            clock += 1
            index += 1
            yield Event(clock) if bit else Through(clock)
        if index < driver.length:
            yield Tail(driver, index)

    def statistics(self):
        return {**self.metrics, "stream_nodes_created": len(self.nodes),
                "memoized_event_coordinates": sum(len(node.events) for node in self.nodes),
                "eroder_nodes": len(self.eroders), "queue_work": self.oracle.statistics(),
                "known_code_coordinates_retained": sum(len(code) for code in self.oracle.codes.values()),
                "constructor_work": self.oracle.constructor_work,
                "eroder_literal_steps": sum(r["literal_steps"] for r in self.eroder_work.values()),
                "largest_eroder_waits": [dict(state=state, **record) for state, record in
                    sorted(self.eroder_work.items(), key=lambda item: item[1]["literal_steps"],
                           reverse=True)[:10]]}


def lazy_count(width, prefix_width=8, max_queue_steps=1000000,
               max_actions=1000000, bounded_queries=True, cache_edges=False,
               split_eroders=False, split_queues=False):
    if type(width) is not int or width < 1 or prefix_width < 0:
        raise ValueError("positive width and nonnegative prefix bound required")
    started = time.monotonic()
    catalogue = PrefixCycles(min(prefix_width, width-1)) if prefix_width else None
    arena = LazyCodes(width, max_queue_steps, cache_edges, bounded_queries,
                      split_eroders, split_queues)
    code = arena.literal(tuple(range(1, width+1)))
    clock, actions, segments, macro_clock = 0, 0, [], 0
    while True:
        if clock and all(arena.event(code, i) == i+1 for i in range(width)):
            break
        if actions >= max_actions:
            raise CodeLimit("lazy code action budget exhausted")
        actions += 1
        jump = None
        if catalogue is not None:
            observed = tuple(arena.event(code, i) for i in range(min(width, catalogue.max_width+1)))
            jump = catalogue.best_jump(observed)
        if jump is not None:
            k, elapsed = jump["width"], jump["elapsed"]
            prefix = tuple(arena.event(code, i) for i in range(k))
            code = arena.joined(prefix, arena.view(code, k, -elapsed))
            payload = jump["terminal_bits"], jump["phase"]
            macro_clock += elapsed
        else:
            first = arena.event(code, 0)
            if first > 1:
                elapsed = first-1
                code = arena.view(code, shift=-elapsed)
                payload = 0
            elif width > 1 and arena.event(code, 1) > 2:
                elapsed = arena.event(code, 1)-2
                code = arena.joined((1,), arena.view(code, 1, -elapsed))
                payload = 1
            else:
                code = arena.insert(arena.view(code, 1, -1))
                elapsed, payload = 1, 1
        segments.append((clock+1, clock+elapsed, payload))
        clock += elapsed
    epsilon = 0
    if clock % 2 == 0:
        target = (width+clock//2) % clock or clock
        left, _, payload = next(s for s in segments if s[0] <= target <= s[1])
        epsilon = payload if isinstance(payload, int) else payload[0][(payload[1]+target-left) % len(payload[0])]
    return {"width": width, "period": clock, "epsilon": epsilon,
            "pulses": (1+epsilon)*clock-width+1, "code_actions": actions,
            "prefix_cycle_sweeps": macro_clock, "stored_clock_segments": len(segments),
            "work": arena.statistics(),
            "prefix_catalogue_work": catalogue.work if catalogue else None,
            "seconds": time.monotonic()-started}
