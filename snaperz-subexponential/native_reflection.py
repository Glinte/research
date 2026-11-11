"""Exact first outward-and-returning excursion of a single native deficit.

The resulting boundary word is different from the initial one. This is
one composable interval identity, not a primitive-period algorithm.
"""

from dataclasses import dataclass

from native_delay_line import FLUX, DRIVER, RECEIVER, NativeDelayLine
from snaperz import sweep


D = (0, 4, 5, 5, 5, 5)
W = (5, 5, 0, 4, 5, 5)
E = (5,) * 6
FRONT = E + D + E
C = ((1, 3, 0, 2, 1, 5, 0, 4, 0, 4),
     (1, 3, 0, 4, 0, 0, 3, 1, 3, 5),
     (1, 3, 0, 4, 1, 1, 0, 6, 0, 4))
V = (7, 9, 0, 4, 5, 5)
T = (1, 3, 0, 0, 0, 0, 1, 1, 1, 1)
RETURNED_HEAD = (1, 3, 0, 4, 1, 1, 0, 8, 0, 8)


@dataclass(frozen=True)
class BlockWord:
    """A constant-size list of explicitly supplied repeated blocks."""

    blocks: tuple

    def __post_init__(self):
        blocks = tuple((tuple(word), count) for word, count in self.blocks)
        for word, count in blocks:
            if not word or type(count) is not int or count < 0:
                raise ValueError('nonempty words and nonnegative repeat counts required')
            if any(type(a) is not int or a < 0 for a in word):
                raise ValueError('nonnegative integer occupancies required')
        object.__setattr__(self, 'blocks', blocks)

    @property
    def width(self):
        return sum(len(word)*count for word, count in self.blocks)

    @property
    def mass(self):
        return sum(sum(word)*count for word, count in self.blocks)

    def coordinate(self, index):
        if type(index) is not int or not 0 <= index < self.width:
            raise ValueError('coordinate outside the word')
        for word, count in self.blocks:
            size = len(word)*count
            if index < size:
                return word[index % len(word)]
            index -= size
        raise AssertionError('unreachable coordinate')

    def materialize(self, *, max_width=1000000):
        if type(max_width) is not int or max_width < 1 or self.width > max_width:
            raise ValueError('invalid or exceeded materialization limit')
        return tuple(a for word, count in self.blocks for _ in range(count) for a in word)


@dataclass(frozen=True)
class NativeReflection:
    """A first reflection at delay length k divisible by six, k >= 24."""

    length: int

    def __post_init__(self):
        if type(self.length) is not int or self.length < 24 or self.length % 6:
            raise ValueError('delay length must be a multiple of six at least 24')

    @property
    def width(self):
        return 4*self.length+10

    @property
    def elapsed_sweeps(self):
        return 6*self.length

    def initial(self):
        k = self.length
        return BlockWord((((1, 1, 3, 3), 1), (D, k//6),
                          (RECEIVER[0], 1), ((0,), 3*k+2)))

    def endpoint(self):
        k = self.length
        return BlockWord(((RETURNED_HEAD, 1), (W, k//6-1),
                          (T, 1), ((0,), 3*k-4)))

    def milestones(self):
        """Six symbolic states whose intervening identities are certified."""
        k = self.length
        m = k//6-4
        return (
            (0, self.initial()),
            (24, BlockWord(((C[0], 1), (FRONT, 1), (D, m),
                             (RECEIVER[0], 1), ((0,), 3*k+2)))),
            (k, BlockWord(((C[m % 3], 1), (W, m), (FRONT, 1),
                            (RECEIVER[0], 1), ((0,), 3*k+2)))),
            (k+108, BlockWord(((C[m % 3], 1), (W, m), (V, 1),
                                (W, 2), (T, 1), ((0,), 3*k-4)))),
            (6*k-12, BlockWord(((C[0], 1), (V, 1), (W, m+2),
                                 (T, 1), ((0,), 3*k-4)))),
            (6*k, self.endpoint()),
        )

    def from_single_deficit(self, rank):
        """Compose the earlier inward transport with this reflected excursion."""
        line = NativeDelayLine(self.length, (rank,))
        return {'elapsed_sweeps': line.first_driver_time+self.elapsed_sweeps,
                'terminal_one_visits': 0, 'endpoint': self.endpoint(),
                'source_sweeps_in_constructor': 0}


def _driven_step(state, incoming, right):
    a = list(state)+[right]
    a[0] += incoming
    if min(a) < 0:
        raise AssertionError('invalid prescribed input')
    result = sweep(a)
    return result[:-1], result[-1]-right


def _affine_packet_certificate():
    """For every a,b >= 0, transport W V(a,b) -> V(a,b) W in 30 ticks.

    Affine triples contain the two nonnegative variable coefficients and
    a constant. Every push branch has constant at least two; the other
    branches are identically zero or one. No parameter samples are used.
    """
    def constant(a):
        return (0, 0, a)

    def add(a, b):
        return tuple(x+y for x, y in zip(a, b))

    packet = [(1, 0, 5), (0, 1, 5)] + [constant(a) for a in W[2:]]
    state = [constant(a) for a in W]+packet
    gates = 0
    for time in range(30):
        incoming = FLUX[(time+2) % 6]
        if incoming < 0:
            assert state[0] == constant(4)
        state[0] = add(state[0], constant(incoming))
        right = constant(4+FLUX[(time+1) % 6])
        state.append(right)
        for i in range(12):
            value = state[i]
            if value == constant(0):
                pass
            elif value == constant(1):
                state[i], state[i+1] = add(state[i+1], constant(1)), constant(0)
            else:
                assert min(value[:2]) >= 0 and value[2] >= 2
                state[i] = add(value, constant(-1))
                state[i+1] = add(state[i+1], constant(1))
            gates += 1
        assert state.pop() == add(right, constant(incoming))
    assert state == packet+[constant(a) for a in W]
    return {'nonnegative_parameters': 2, 'affine_gates_checked': gates,
            'elapsed_sweeps': 30, 'parameter_samples_used': 0}


def reflection_certificate():
    """Finite local checks that compose to the all-length reflection theorem."""
    work = {'scalar_local_gates': 0}

    # Kickoff: either another D block or the actual original receiver follows.
    for receiver_follows in (False, True):
        state = (1, 1, 3, 3)+D*4
        for time in range(24):
            right = RECEIVER[time % 6][0] if receiver_follows else 4+FLUX[(time-1) % 6]
            state, outgoing = _driven_step(state, 0, right)
            assert outgoing == FLUX[time % 6]
            work['scalar_local_gates'] += len(state)
        assert state == C[0]+FRONT

    # Three six-tick driver phases, with the new six-tick outgoing signal.
    state = C[0]
    for time in range(18):
        state, outgoing = _driven_step(state, 0, 4+FLUX[(time+1) % 6])
        assert outgoing == FLUX[(time+2) % 6]
        work['scalar_local_gates'] += len(state)
        if time % 6 == 5:
            assert state == C[((time+1)//6) % 3]

    # The outgoing front consumes one old-clock block per six sweeps.
    state = FRONT+D
    for time in range(6):
        incoming = FLUX[(time+2) % 6]
        if incoming < 0:
            assert state[0] == 4
        state, outgoing = _driven_step(state, incoming, 4+FLUX[(time-1) % 6])
        assert outgoing == FLUX[time % 6]
        work['scalar_local_gates'] += len(state)
    assert state == W+FRONT

    # Finite receiver scattering. Its left reset always removes four units
    # through time 108, so it does not yet perturb the prefix on its left.
    state = FRONT+RECEIVER[0]+(0,)*12
    for time in range(108):
        incoming = FLUX[(time+2) % 6]
        if incoming < 0:
            assert state[0] == 4
        state, outgoing = _driven_step(state, incoming, 0)
        assert outgoing == 0 and state[-1] == 0
        work['scalar_local_gates'] += len(state)
    assert state == V+W*2+T+(0,)*6

    # The new receiver has period six under this input and emits zero.
    state = T
    for time in range(6):
        incoming = FLUX[(time+2) % 6]
        if incoming < 0:
            assert state[0] == 4
        state, outgoing = _driven_step(state, incoming, 0)
        assert outgoing == 0
        work['scalar_local_gates'] += len(state)
    assert state == T

    # The two returned amplitudes are absorbed in twelve ordinary sweeps.
    state = C[0]+V
    for time in range(12):
        state, outgoing = _driven_step(state, 0, 4+FLUX[(time+1) % 6])
        assert outgoing == FLUX[(time+2) % 6]
        work['scalar_local_gates'] += len(state)
    assert state == RETURNED_HEAD+W
    return {'kickoff_sweeps': 24, 'front_block_sweeps': 6,
            'driver_period': 18, 'receiver_scattering_sweeps': 108,
            'new_receiver_period': 6, 'absorption_sweeps': 12,
            'packet_transport': _affine_packet_certificate(), 'work': work}
