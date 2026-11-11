"""Exact normal form for cycles whose occupancies never exceed three.

The recognizer uses the all-width pulse argument in bounded-three-cycles.md.
No orbit catalogue or long power is used to recognize or advance a state.
"""

from dataclasses import dataclass
from math import lcm


TAIL_CYCLES = {
    0: ((),),
    1: ((1,),),
    2: ((2, 0), (1, 1)),
    3: ((3, 0, 0), (2, 1, 0), (1, 1, 1), (2, 0, 1), (1, 2, 0)),
    4: ((1, 1, 2, 0), (2, 0, 1, 1), (1, 2, 0, 1),
        (3, 0, 0, 1), (2, 1, 0, 1)),
    5: ((1, 1, 2, 0, 1), (2, 0, 1, 2, 0), (1, 2, 0, 1, 1),
        (3, 0, 0, 2, 0), (2, 1, 0, 1, 1)),
}
TAIL_INDEX = {state: (width, phase) for width, cycle in TAIL_CYCLES.items()
              for phase, state in enumerate(cycle)}


def shield_block(width, phase=0):
    """One of the three phases of the primitive silent block of this width."""
    if type(width) is not int or width < 4 or type(phase) is not int:
        raise ValueError('integer width >= 4 and integer phase required')
    phase %= 3
    if width == 4:
        return ((2, 2, 0, 0), (1, 2, 1, 0), (3, 0, 1, 0))[phase]
    out = list(((2, 2, 0), (1, 2, 2), (3, 0, 1))[phase])
    passing = width-5
    out.extend((1, 0, 2)[(phase-j) % 3] for j in range(passing))
    out.extend(((1, 0, 1)[(phase-passing) % 3], 0))
    return tuple(out)


def _catalan(state):
    height = 0
    for value in state:
        if type(value) is not int or value < 0:
            return False
        height += value-1
        if height < 0:
            return False
    return height == 0


def _chi(a, b, c):
    if a == 1:
        return b >= 2 and c > 0
    if b == 0:
        return a >= 3 and c > 0
    return b >= 2


@dataclass(frozen=True, slots=True)
class NormalForm:
    shields: tuple  # (width, phase), in spatial order
    tail_width: int
    tail_phase: int

    @property
    def width(self):
        return sum(width for width, _ in self.shields)+self.tail_width

    @property
    def period(self):
        return lcm(3 if self.shields else 1, len(TAIL_CYCLES[self.tail_width]))

    def state_at(self, time):
        if type(time) is not int:
            raise ValueError('integer time required')
        out = []
        shift = time % 3
        for width, phase in self.shields:
            out.extend(shield_block(width, phase+shift))
        cycle = TAIL_CYCLES[self.tail_width]
        out.extend(cycle[(self.tail_phase+time % len(cycle)) % len(cycle)])
        return tuple(out)

    def terminal_visits(self, duration):
        """Sum the pre-sweep terminal bits at times 0,...,duration-1."""
        if type(duration) is not int or duration < 0:
            raise ValueError('nonnegative integer duration required')
        if not self.tail_width:
            return 0
        cycle = TAIL_CYCLES[self.tail_width]
        full, remaining = divmod(duration, len(cycle))
        return full*sum(x[-1] for x in cycle)+sum(
            cycle[(self.tail_phase+t) % len(cycle)][-1]
            for t in range(remaining))


def recognize(state):
    """Return the unique normal form, or None if the orbit ever exceeds 3.

    Invalid Catalan input is an error. The empty formal state is accepted.
    The algorithm performs O(width) coordinate work, with no sweeps.
    """
    state = tuple(state)
    if not _catalan(state):
        raise ValueError('a Catalan state is required')
    if any(value > 3 for value in state):
        return None
    start, shields = 0, []
    while len(state)-start >= 3 and _chi(*state[start:start+3]):
        height = 0
        for end in range(start, len(state)):
            height += state[end]-1
            if end-start >= 2 and height == 0:
                break
        else:
            raise AssertionError('a Catalan residual has no final contact')
        width = end-start+1
        if width < 4:
            return None
        phase = {2: 0, 1: 1, 3: 2}[state[start]]
        if state[start:end+1] != shield_block(width, phase):
            return None
        shields.append((width, phase))
        start = end+1
    tail = TAIL_INDEX.get(state[start:])
    if tail is None:
        return None
    return NormalForm(tuple(shields), *tail)


def advance(state, duration):
    """Exact endpoint, duration and terminal count, without orbit discovery."""
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer duration required')
    form = recognize(state)
    if form is None:
        raise ValueError('the state does not belong to a bounded-three cycle')
    visits = form.terminal_visits(duration)
    return dict(endpoint=form.state_at(duration), elapsed=duration,
                terminal_visits=visits, terminal_parity=visits % 2,
                primitive_period=form.period,
                shields=form.shields, tail_width=form.tail_width,
                tail_phase=form.tail_phase, literal_sweeps=0)


def _poly_product(a, b, work):
    """Multiply modulo X^4-X^3-3, charging the fixed arithmetic circuit."""
    out = [0]*7
    for i in range(4):
        for j in range(4):
            out[i+j] += a[i]*b[j]
    for degree in range(6, 3, -1):
        out[degree-1] += out[degree]
        out[degree-4] += 3*out[degree]
    if work is not None:
        work['polynomial_products'] = work.get('polynomial_products', 0)+1
        work['integer_products'] = work.get('integer_products', 0)+19
    return tuple(out[:4])


def shield_count(width, work=None):
    """Coefficient of (1-z)/(1-z-3z^4), in O(log(width+1)) arithmetic."""
    if type(width) is not int:
        raise ValueError('integer width required')
    if width < 0:
        return 0
    result, base, exponent = (1, 0, 0, 0), (0, 1, 0, 0), width
    while exponent:
        if exponent & 1:
            result = _poly_product(result, base, work)
        exponent >>= 1
        if exponent:
            base = _poly_product(base, base, work)
    return result[0]


def cycle_counts(width, work=None):
    """Numbers of nonempty cycles, separated by primitive period.

    Width zero reports the formal empty state separately. Integer sizes
    grow linearly with width; logarithmic arithmetic is not logarithmic
    bit complexity.
    """
    if type(width) is not int or width < 0:
        raise ValueError('nonnegative integer width required')
    q = [shield_count(width-i, work)-int(width-i == 0) for i in range(6)]
    counts = {1: int(width == 1), 2: int(width == 2),
              3: (q[0]+q[1])//3, 5: int(3 <= width <= 5),
              6: q[2]//3, 15: sum(q[3:6])//3}
    assert (q[0]+q[1]) % 3 == q[2] % 3 == sum(q[3:6]) % 3 == 0
    return dict(width=width, cycles=counts, formal_empty_states=int(width == 0),
                states=int(width == 0)+sum(period*count for period, count in counts.items()))
