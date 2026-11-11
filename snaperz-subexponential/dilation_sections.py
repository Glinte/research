"""Weighted dilation checkpoints, with explicitly literal return clocks.

The checkpoint count is small at large block width. No accelerated
first-return constructor is provided: every source sweep below is charged.
"""

from dataclasses import dataclass
from math import comb

from snaperz import sweep


def _charge(work, key, amount):
    if work is not None:
        work[key] = work.get(key, 0)+amount


@dataclass(frozen=True, slots=True)
class DilationSection:
    weights: tuple

    def __post_init__(self):
        object.__setattr__(self, 'weights', tuple(self.weights))
        if not self.weights or any(type(w) is not int or w < 1 for w in self.weights):
            raise ValueError('nonempty positive integer block widths required')

    @property
    def width(self):
        return sum(self.weights)

    def valid(self, word):
        if len(word) != len(self.weights):
            return False
        surplus = 0
        for weight, value in zip(self.weights, word):
            if type(value) is not int or value < 0:
                return False
            surplus += weight*(value-1)
            if surplus < 0:
                return False
        return surplus == 0

    def encode(self, word):
        word = tuple(word)
        if not self.valid(word):
            raise ValueError('word is outside the weighted Catalan domain')
        out = []
        for weight, value in zip(self.weights, word):
            if value:
                out.extend((weight*(value-1)+1,)+(1,)*(weight-1))
            else:
                out.extend((0,)*weight)
        return tuple(out)

    def decode(self, state, work=None):
        state = tuple(state)
        if len(state) != self.width:
            return None
        _charge(work, 'membership_cells', len(state))
        if any(type(v) is not int or v < 0 for v in state):
            return None
        offset, out = 0, []
        for weight in self.weights:
            block = state[offset:offset+weight]
            if not any(block):
                value = 0
            elif block[0] >= 1 and (block[0]-1) % weight == 0 and all(v == 1 for v in block[1:]):
                value = (block[0]-1)//weight+1
            else:
                return None
            out.append(value)
            offset += weight
        return tuple(out) if self.valid(out) else None

    def cardinality(self, work=None):
        """Polynomial-time boundary-mass DP; does not enumerate checkpoints."""
        width, used, counts = self.width, 0, {0: 1}
        for weight in self.weights:
            used += weight
            following = {}
            for mass, count in counts.items():
                for value in range((width-mass)//weight+1):
                    _charge(work, 'cardinality_transitions', 1)
                    total = mass+weight*value
                    if total >= used:
                        following[total] = following.get(total, 0)+count
            counts = following
        return counts.get(width, 0)


def balanced_section(width, grain):
    if any(type(v) is not int or v < 1 for v in (width, grain)):
        raise ValueError('positive integer width and grain required')
    blocks, remainder = divmod(width-1, grain)
    weights = (1,)+(grain,)*blocks+((remainder,) if remainder else ())
    return DilationSection(weights)


def balanced_cardinality_bound(width, grain):
    balanced_section(width, grain)  # Validate parameters.
    blocks = (width-1)//grain
    return (width+1)**2*comb(blocks+width//grain, blocks)


class ReturnBudgetExceeded(RuntimeError):
    pass


@dataclass(frozen=True, slots=True)
class Return:
    endpoint: tuple
    elapsed: int
    terminal_visits: int

    @property
    def terminal_parity(self):
        return self.terminal_visits % 2


def literal_return(section, word, max_sweeps, work=None):
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('a positive literal sweep budget is required')
    source = section.encode(word)
    _charge(work, 'encoded_cells', len(source))
    visits = 0
    for elapsed in range(1, max_sweeps+1):
        visits += source[-1]
        source = sweep(source)
        _charge(work, 'source_sweeps', 1)
        _charge(work, 'source_gates', len(source)-1)
        decoded = section.decode(source, work)
        if decoded is not None:
            return Return(decoded, elapsed, visits)
    raise ReturnBudgetExceeded('first checkpoint return not reached within the literal sweep budget')


def canonical_count(width, grain, max_sweeps):
    """Reference counter only: total source work remains exactly p_width."""
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('a positive literal sweep budget is required')
    section = balanced_section(width, grain)
    root = (width,)+(0,)*(len(section.weights)-1)
    current, period, visits, steps, work = root, 0, 0, 0, {}
    while True:
        remaining = max_sweeps-period
        if remaining < 1:
            raise ReturnBudgetExceeded('canonical lap exceeds the literal sweep budget')
        event = literal_return(section, current, remaining, work)
        current = event.endpoint
        period += event.elapsed
        visits += event.terminal_visits
        steps += 1
        if current == root:
            break
    epsilon = 0 if width == 1 else visits % 2
    pulses = 1 if width == 1 else (1+epsilon)*period-width+1
    return dict(period=period, terminal_visits=visits, epsilon=epsilon,
                pulses=pulses, section_returns=steps, work=work)
