"""Capped recurrent blocks under compressed, zero-net periodic forcing.

The terminal-cap maximum principle bounds recurrent states independently
of mass and input period. Composition is evaluated lazily and all work is
charged. A supplied driver is required; this does not construct the
canonical boundary history.
"""

from dataclasses import dataclass
from math import prod

from snaperz import sweep


def staircase(width, cap):
    if type(width) is not int or width < 1 or type(cap) is not int or cap < 0:
        raise ValueError('positive width and nonnegative terminal cap required')
    return tuple(cap+width-1-i for i in range(width))


def box_size(width, cap):
    return prod(value+1 for value in staircase(width, cap))


@dataclass(frozen=True, slots=True)
class Node:
    length: int
    flux: int
    left: int | None = None
    right: int | None = None
    required: int | None = None


class WordProgram:
    def __init__(self):
        self.nodes = [Node(0, 0)]
        self.letters = {}

    def letter(self, flux, required=None):
        if type(flux) is not int or flux > 1:
            raise ValueError('integer physical flux at most one required')
        if flux < 0:
            if required is None:
                required = -flux
            if type(required) is not int or required != -flux:
                raise ValueError('a negative flux must drain the specified head exactly')
        elif flux == 1:
            if required is not None:
                raise ValueError('unit forward flux has no head requirement')
        elif required is not None and (type(required) is not int or required != 0):
            raise ValueError('zero flux is free or a reset demanding zero')
        key = flux, required
        if key not in self.letters:
            self.letters[key] = len(self.nodes)
            self.nodes.append(Node(1, flux, required=required))
        return self.letters[key]

    def concat(self, left, right):
        if left == 0:
            return right
        if right == 0:
            return left
        a, b = self.nodes[left], self.nodes[right]
        self.nodes.append(Node(a.length+b.length, a.flux+b.flux, left, right))
        return len(self.nodes)-1

    def repeat(self, node, count):
        if type(count) is not int or count < 0:
            raise ValueError('a nonnegative integer repetition count is required')
        result, power = 0, node
        while count:
            if count & 1:
                result = self.concat(result, power)
            count //= 2
            if count:
                power = self.concat(power, power)
        return result

    def word(self, fluxes):
        node = 0
        for flux in fluxes:
            node = self.concat(node, self.letter(flux))
        return node


@dataclass(frozen=True, slots=True)
class Summary:
    endpoint: tuple
    terminal_sum: int


class ConstructionBudgetExceeded(RuntimeError):
    pass


class Evaluator:
    def __init__(self, program, width, cap, max_entries=100000):
        self.program, self.width, self.cap = program, width, cap
        self.ceilings = staircase(width, cap)
        if type(max_entries) is not int or max_entries < 1:
            raise ValueError('a positive summary-entry budget is required')
        self.max_entries, self.cache, self.work = max_entries, {}, {}

    def charge(self, key, value=1):
        self.work[key] = self.work.get(key, 0)+value

    def inside(self, state):
        self.charge('box_coordinate_budget', self.width)
        return len(state) == self.width and all(type(a) is int and 0 <= a <= c
                                               for a, c in zip(state, self.ceilings))

    def summary(self, node_id, state):
        # Explicit frames also support very deep supplied circuits.
        tasks, values = [('evaluate', node_id, tuple(state))], []
        while tasks:
            action, a, b = tasks.pop()
            if action == 'after_left':
                first = values.pop()
                if first is None:
                    self.cache[a] = None
                    values.append(None)
                else:
                    tasks.append(('after_right', a, first))
                    tasks.append(('evaluate', b, first.endpoint))
                continue
            if action == 'after_right':
                second = values.pop()
                result = None if second is None else Summary(
                    second.endpoint, b.terminal_sum+second.terminal_sum)
                self.cache[a] = result
                values.append(result)
                continue
            key, state = (a, b), b
            if key in self.cache:
                self.charge('cache_hits')
                values.append(self.cache[key])
                continue
            if self.work.get('summary_entries', 0) >= self.max_entries:
                raise ConstructionBudgetExceeded('compressed-block summary budget exhausted')
            self.charge('summary_entries')
            node = self.program.nodes[a]
            if not self.inside(state):
                result = None
            elif node.length == 0:
                result = Summary(state, 0)
            elif node.left is not None:
                tasks.append(('after_left', key, node.right))
                tasks.append(('evaluate', node.left, state))
                continue
            elif node.required is not None and state[0] != node.required:
                result = None
            else:
                source = list(state)
                source[0] += node.flux
                if source[0] < 0:
                    result = None
                else:
                    endpoint = sweep(source)
                    self.charge('leaf_sweeps')
                    self.charge('leaf_gates', self.width-1)
                    result = Summary(endpoint, state[-1]) if self.inside(endpoint) else None
            self.cache[key] = result
            values.append(result)
        assert len(values) == 1
        return values[0]

    def prefix(self, node_id, state, length):
        node = self.program.nodes[node_id]
        if type(length) is not int or not 0 <= length <= node.length:
            raise ValueError('prefix length outside the supplied word')
        state, visits = tuple(state), 0
        while length:
            self.charge('prefix_nodes')
            node = self.program.nodes[node_id]
            if length == node.length:
                result = self.summary(node_id, state)
                return None if result is None else Summary(result.endpoint, visits+result.terminal_sum)
            left_length = self.program.nodes[node.left].length
            if length <= left_length:
                node_id = node.left
            else:
                first = self.summary(node.left, state)
                if first is None:
                    return None
                state, visits = first.endpoint, visits+first.terminal_sum
                length -= left_length
                node_id = node.right
        return Summary(state, visits)

    def recurrent(self, node_id, state):
        """Recognize perpetual legal forcing and the terminal cap exactly."""
        node = self.program.nodes[node_id]
        if node.length == 0 or node.flux != 0:
            raise ValueError('a nonempty zero-net periodic input word is required')
        root = tuple(state)
        if len(root) != self.width or any(type(a) is not int or a < 0 for a in root):
            raise ValueError('a nonnegative integer state of the chosen width is required')
        if not self.inside(root):
            return None
        states, rewards, totals, seen, current = [], [], [0], set(), root
        while current not in seen:
            seen.add(current)
            states.append(current)
            self.charge('word_map_steps')
            result = self.summary(node_id, current)
            if result is None:
                return None
            rewards.append(result.terminal_sum)
            totals.append(totals[-1]+result.terminal_sum)
            current = result.endpoint
        assert current == root, 'a partial injection cannot enter another cycle'
        return DrivenCycle(self, node_id, tuple(states), tuple(rewards), tuple(totals))


@dataclass(frozen=True, slots=True)
class DrivenCycle:
    evaluator: Evaluator
    node_id: int
    states: tuple
    rewards: tuple
    reward_prefix: tuple

    @property
    def input_period(self):
        return self.evaluator.program.nodes[self.node_id].length

    @property
    def joint_period(self):
        # The clock is the phase of the DECLARED input word. It need not
        # be the primitive period of the physical suffix alone.
        return self.input_period*len(self.states)

    def advance(self, duration):
        if type(duration) is not int or duration < 0:
            raise ValueError('a nonnegative integer duration is required')
        blocks, remainder = divmod(duration, self.input_period)
        laps, phase = divmod(blocks, len(self.states))
        visits = laps*self.reward_prefix[-1]+self.reward_prefix[phase]
        ending = self.evaluator.prefix(self.node_id, self.states[phase], remainder)
        assert ending is not None
        visits += ending.terminal_sum
        return dict(endpoint=ending.endpoint, elapsed=duration, terminal_sum=visits,
                    terminal_parity=visits % 2, joint_period=self.joint_period)
