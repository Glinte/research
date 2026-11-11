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


def balanced_cardinality(width, grain):
    balanced_section(width, grain)
    blocks, remainder = divmod(width-1, grain)
    reduced_width = blocks+1
    catalan = comb(2*reduced_width, reduced_width)//(reduced_width+1)
    return (2 if remainder else 1)*catalan


def dilate_word(word, grain):
    """Raw block substitution, including non-Catalan subwords."""
    if type(grain) is not int or grain < 1:
        raise ValueError('a positive integer grain is required')
    out = []
    for value in word:
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer coordinates required')
        out.extend((grain*(value-1)+1,)+(1,)*(grain-1) if value else (0,)*grain)
    return tuple(out)


def binary_tail_encode(grain, word, tail=()):
    """Head dilation with an arbitrary supplied binary terminal word."""
    word, tail = tuple(word), tuple(tail)
    if not word or not DilationSection((1,)*len(word)).valid(word):
        raise ValueError('a nonempty ordinary Catalan word is required')
    if type(grain) is not int or grain < 1:
        raise ValueError('a positive integer grain is required')
    if any(type(bit) is not int or bit not in (0, 1) for bit in tail):
        raise ValueError('the terminal word must be binary')
    head = grain*(word[0]-1)+1+len(tail)-sum(tail)
    return (head,)+dilate_word(word[1:], grain)+tail


def pack_balanced(width, grain, word, bit=0):
    section = balanced_section(width, grain)
    blocks, remainder = divmod(width-1, grain)
    word = tuple(word)
    if len(word) != blocks+1 or type(bit) is not int or bit not in (0, 1) or (not remainder and bit):
        raise ValueError('invalid reduced width or remainder bit')
    state = binary_tail_encode(grain, word, (bit,)*remainder)
    assert section.decode(state) is not None
    return state


def unpack_balanced(width, grain, state):
    section = balanced_section(width, grain)
    raw = section.decode(state)
    if raw is None:
        return None
    remainder = (width-1) % grain
    bit = raw[-1] if remainder else 0
    head = (raw[0]-1-remainder*(1-bit))//grain+1
    word = (head,)+(raw[1:-1] if remainder else raw[1:])
    assert pack_balanced(width, grain, word, bit) == tuple(state)
    return word, bit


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
