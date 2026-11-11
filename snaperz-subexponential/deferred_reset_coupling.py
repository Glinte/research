"""Exact coupled powers with ordinary tree powers deferred until contact.

Only a graft's first two trees and a pull's first tree need their current
states. Other trees retain their birth state and an absolute timestamp.
The rightmost tree also owns the terminal observations until it is edited.
"""

from bisect import bisect_left, bisect_right
from collections import deque
from dataclasses import dataclass

from completion_from_code import catalan
from erasure_marginal_clock import natural
from reset_coupling import ResetCoupledPowers, deficit_factors


@dataclass
class DatedTree:
    state: tuple
    time: int


class DeferredForest:
    """A single live forest; its records are released even on a capped run."""

    def __init__(self, owner, parts):
        self.owner = owner
        self.time = self.visits = self.held = 0
        self.parts = deque()
        owner.charge('deferred_tree_creations', len(parts))
        owner.hold(len(parts))
        self.held = len(parts)
        self.parts.extend(DatedTree(part, 0) for part in parts)
        owner.work['maximum_live_forest_trees'] = max(
            owner.work['maximum_live_forest_trees'], len(parts))

    def close(self):
        self.owner.active -= self.held
        self.held = 0

    def advance(self, steps):
        assert steps >= 0
        self.owner.charge('deferred_clock_additions')
        self.time += steps

    def current(self, tree, terminal):
        owner = self.owner
        owner.charge('deferred_materialization_checks')
        steps = self.time - tree.time
        assert steps >= 0
        if tree.state and steps:
            owner.charge('deferred_power_queries')
            owner.work['maximum_tail_query_width'] = max(
                owner.work['maximum_tail_query_width'], len(tree.state))
            owner.work['maximum_deferred_duration'] = max(
                owner.work['maximum_deferred_duration'], steps)
            result = owner.tail.power(tree.state, steps)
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
        owner = self.owner
        extra = len(words) - count
        owner.charge('deferred_tree_creations', len(words))
        owner.charge('deferred_edit_references', len(words) + count)
        if extra > 0:
            owner.hold(extra)
        else:
            owner.active += extra
        self.held += extra
        for _ in range(count):
            self.parts.popleft()
        self.parts.extendleft(DatedTree(word, self.time) for word in reversed(words))
        owner.work['maximum_live_forest_trees'] = max(
            owner.work['maximum_live_forest_trees'], len(self.parts))

    def arrival(self):
        assert len(self.parts) >= 2
        first = self.current(self.parts[0], False)
        second = self.current(self.parts[1], len(self.parts) == 2)
        merged = first + (0,) + second
        self.owner.charge('deferred_graft_coordinates', 2 * len(merged))
        merged = (merged[0] + 1,) + merged[1:]
        self.replace_front(2, (merged,))
        self.advance(1)

    def pull(self):
        first = self.current(self.parts[0], len(self.parts) == 1)
        payload = first[0] if first else 0
        if payload:
            self.owner.charge('deferred_ungraft_coordinates', 3 * len(first))
            children = deficit_factors((0,) + first[1:])
            assert len(children) == payload + 1
            self.replace_front(1, children)
        self.owner.work['total_pull_payload'] += payload
        self.advance(1)
        return payload

    def respond(self, trace, index, steps):
        if trace.pending is None:
            self.advance(steps)
            return
        first = bisect_left(trace.emissions, index - steps + 1)
        last = bisect_right(trace.emissions, index)
        self.owner.charge('emission_searches', 2 * (len(trace.emissions).bit_length() + 1))
        elapsed = 0
        for emission in reversed(trace.emissions[first:last]):
            time = index - emission + 1
            self.advance(time - elapsed - 1)
            self.arrival()
            self.owner.work['unit_arrivals'] += 1
            elapsed = time
        self.advance(steps - elapsed)

    def finish(self):
        self.owner.charge('deferred_final_tree_references', len(self.parts))
        words = [self.current(tree, i == len(self.parts) - 1)
                 for i, tree in enumerate(self.parts)]
        return tuple(value for i, word in enumerate(words)
                     for value in ((0,) if i else ()) + word)


class DeferredResetPowers(ResetCoupledPowers):
    """Same paid prefix kernels; batch child powers across intervening returns."""

    def power(self, source, steps):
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
        forest = DeferredForest(self, deficit_factors(source[cut:]))
        left, remaining = source[:cut], steps
        try:
            while remaining:
                self.charge('coupled_blocks')
                trace, index = self.kernel(left)
                self.work['quiet_cycle_answers'] += int(trace.pending is None)
                safe = remaining if trace.pending is None else min(remaining, index)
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
                remaining -= 1
                self.work['pulls'] += 1
                self.work['zero_payload_pulls'] += int(payload == 0)
            self.charge('final_endpoint_coordinates', len(source))
            tail = forest.finish()
            assert forest.time == steps and len(left) + len(tail) == len(source)
            return dict(state=left + tail, clock=steps, visits=forest.visits)
        finally:
            forest.close()
