"""Exact locality and supplied-input evaluation on quiet backgrounds.

The incoming word must be supplied as a WordProgram. This module does
not construct canonical boundary histories. Work counters include the
full background validation and the reused lazy map evaluator.
"""

from dataclasses import dataclass
from math import comb

from snaperz import catalan_number
from terminal_cap_blocks import Evaluator


def in_domain(state):
    """Every suffix fits in its number of cells."""
    total = 0
    for length, value in enumerate(reversed(state), 1):
        if type(value) is not int or value < 0:
            return False
        total += value
        if total > length:
            return False
    return True


def is_quiet(state):
    return (all(type(a) is int and a >= 0 for a in state)
            and all(a == 0 or (a == 1 and b == 0)
                    for a, b in zip(state, state[1:])))


@dataclass(frozen=True, slots=True)
class QuietCut:
    prefix: tuple
    suffix: tuple
    headroom: int

    @property
    def width(self):
        return len(self.prefix)

    @property
    def quiet_states(self):
        return comb(self.headroom, sum(self.prefix))

    @property
    def domain_states(self):
        return catalan_number(self.width+1)


class NoQuietBarrier(ValueError):
    pass


def quiet_cut(state, headroom):
    state = tuple(state)
    if type(headroom) is not int or headroom < 0:
        raise ValueError('nonnegative integer headroom required')
    if not state or state[0] != 0 or not is_quiet(state):
        raise ValueError('a nonempty fixed word with zero head is required')
    zeros = 0
    for k, value in enumerate(state):
        zeros += value == 0
        if zeros == headroom+1:
            cut = QuietCut(state[:k], state[k:], headroom)
            assert k <= 2*headroom and in_domain(cut.prefix)
            assert k-sum(cut.prefix) == headroom
            return cut
    raise NoQuietBarrier('the fixed word has no zero with the required capacity')


def input_extrema(program, node_id):
    """Return minimum/maximum cumulative input, counting the empty prefix.

    WordProgram creates topologically ordered concatenation nodes.
    All stored nodes through node_id are charged, even if unused.
    """
    if type(node_id) is not int or not 0 <= node_id < len(program.nodes):
        raise ValueError('a valid input-program node is required')
    bounds = []
    for node in program.nodes[:node_id+1]:
        if node.left is None:
            bounds.append((min(0, node.flux), max(0, node.flux)))
        else:
            a, b = bounds[node.left], bounds[node.right]
            shift = program.nodes[node.left].flux
            bounds.append((min(a[0], shift+b[0]), max(a[1], shift+b[1])))
    return bounds[node_id]


class CapacityEvaluator(Evaluator):
    """Use the existing clock/count composition with the exact D_k domain."""

    def __init__(self, program, width, max_entries=100000):
        super().__init__(program, width, 1, max_entries)

    def inside(self, state):
        self.charge('domain_coordinate_budget', self.width)
        return len(state) == self.width and in_domain(state)


@dataclass(frozen=True, slots=True)
class QuietResult:
    endpoint: tuple
    elapsed: int
    terminal_visits: int
    prefix_terminal_visits: int
    cut: QuietCut
    work: dict


def evaluate_quiet(program, node_id, state, max_entries=100000, work=None):
    """Evaluate a supplied compressed physical word, or return None if illegal.

    A missing barrier is a domain error, not evidence of an illegal word.
    Counts use pre-sweep states. The full terminal stays fixed; the extra
    prefix count records its changing terminal, which is always a bit.
    An optional work dictionary also receives costs of rejected words.
    """
    state = tuple(state)
    low, high = input_extrema(program, node_id)
    cut = quiet_cut(state, high)
    if work is None:
        work = {}
    for key, value in dict(grammar_metadata_nodes=node_id+1,
                           background_coordinate_budget=len(state),
                           barrier_scan_cells=cut.width+1,
                           endpoint_coordinate_budget=len(state)).items():
        work[key] = work.get(key, 0)+value
    if cut.width == 0:
        # No mass exists left of the barrier. Only all-zero words are legal.
        if low != 0:
            return None
        endpoint, visits = (), 0
    else:
        evaluator = CapacityEvaluator(program, cut.width, max_entries)
        answer = evaluator.summary(node_id, cut.prefix)
        for key, value in evaluator.work.items():
            work[key] = work.get(key, 0)+value
        if answer is None:
            return None
        endpoint, visits = answer.endpoint, answer.terminal_sum
    elapsed = program.nodes[node_id].length
    return QuietResult(endpoint+cut.suffix, elapsed,
                       elapsed*int(state[-1] == 1), visits, cut, dict(work))
