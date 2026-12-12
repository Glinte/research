"""Index cycles in the nine-halves divider construction with free relay labels."""

from functools import cache

from cut_time_divider_loop import retime
from divider_growth_clock import LONG_TAIL, Parameters, certificate, long_count
from divider_order import lap, pulses, witness
from divider_pairs import compress, expand
from frontier_divider import advance, retreat

LOOP = tuple(map(int, "003100323"))


@cache
def _boundary_states():
    return frozenset(state for state, _, _ in certificate(LONG_TAIL, 256))


def _undo(z, bit):
    """Undo one ordinary tick with known input to this tail."""
    out = []
    for a in z:
        x = (a+bit) % 4
        out.append(x)
        bit = int(x == 3)
    return tuple(out)


def cycles(k):
    """Number of distinct cycles in the family after k lifts from one digit."""
    return 3**(long_count(k).length-1-24*k)


def representative(k, index=0):
    """One canonical vector per family cycle, indexed from zero."""
    if type(index) is not int or not 0 <= index < cycles(k):
        raise ValueError("cycle index outside the specified family")
    return _build((2,), (0,)*k, index)


def _loop_at(z):
    """Choose one compatible loop phase covariantly under all time shifts."""
    data = list(pulses(z[:15]))
    p, packet = data[6]
    q, anchor = data[15]
    if p != 64 or q != 256 or anchor.bit_count() != 1:
        return None
    phase = anchor.bit_length()-1
    for delay in range(phase, phase+64):
        x = delay % 64
        if packet == ((15 << x) | (15 >> (64-x))) & ((1 << 64)-1):
            return retime(LOOP, delay)
    return None


def _build(z, padding, index):
    for copies in padding:
        layers = []
        for i in range(4):
            labels = [0]
            for _ in range(1, len(z) << i):
                index, digit = divmod(index, 3)
                labels.append(digit)
            layers.append(labels)
        # Move the phase correction down through the four pairings.
        motion = 0
        phases = []
        for labels in reversed(layers):
            motion, phase = divmod(motion-sum(labels), 4)
            phases.append(phase)
        for _ in range(-motion):
            z = advance(z)
        for labels, phase in zip(layers, reversed(phases)):
            z = expand(z, labels, phase)
        if copies:
            z = z[:6]+_loop_at(z)*copies+z[6:]
        z += LONG_TAIL
    return z


def _decode(z, padding=None):
    z = tuple(z)
    if any(type(x) is not int or x not in range(4) for x in z):
        raise ValueError("base-four digits required")
    index = k = 0
    while (len(z) > 1 if padding is None else k < len(padding)):
        if padding is not None and (copies := padding[-1-k]):
            end = 6+len(LOOP)*copies
            loops = z[6:end]
            z = z[:6]+z[end:]
            template = _loop_at(z)
            if template is None or loops != template*copies:
                return None
        n = len(z)-len(LONG_TAIL)
        if n <= 0 or n % 16:
            return None
        z, tail = z[:n], z[n:]
        bit = int(z[-1] == 3)
        offset, scale = 0, 1
        for _ in range(4):
            pair = compress(z)
            if pair is None:
                return None
            for d in reversed(pair.labels[1:]):
                index = 3*index+d
            offset += scale*(pair.phase+sum(pair.labels))
            scale *= 4
            z = pair.digits
        for _ in range(offset % scale):
            tail = _undo(tail, bit)
        if tail not in _boundary_states():
            return None
        k += 1
    return (k, index, z) if z else None


def orbit(z):
    """Return (number of lifts, cycle index) from any phase, or None."""
    result = _decode(z)
    return result[:2] if result is not None else None


def plan(n):
    """Seed length and numbers of inserted loops at successive lifts."""
    if type(n) is not int or n < 260:
        raise ValueError("use at least 260 digits")
    k = (((3*n+4)//49).bit_length()-1)//4
    scale = 16**k
    extra = 20*((scale-1)//15)
    seed = 7+((n-extra-7*scale)*pow(scale, -1, 9)) % 9
    diff = (n-extra-seed*scale)//9
    padding = [diff >> (4*(k-1))]
    padding.extend((diff >> (4*i)) % 16 for i in reversed(range(k-1)))
    return seed, tuple(padding)


@cache
def _seed(s):
    return witness(s+1)[:-1]


@cache
def _seed_lap(s):
    return lap(_seed(s))


def padded_count(n):
    """Length, primitive slot period and pulse count at arbitrary n >= 260."""
    s, padding = plan(n)
    data = _seed_lap(s)
    _, p, m = long_count(len(padding), (s, data.slots, data.pulses))
    return Parameters(n, p, m)


def padded_cycles(n):
    """Number of indexed cycles at arbitrary n >= 260."""
    s, padding = plan(n)
    return 3**(n-s-24*len(padding)-9*sum(padding))


def padded_representative(n, index=0):
    """Construct the indexed cycle representative at arbitrary n >= 260."""
    if type(index) is not int or not 0 <= index < padded_cycles(n):
        raise ValueError("cycle index outside the specified family")
    s, padding = plan(n)
    return _build(_seed(s), padding, index)


def padded_orbit(z):
    """Recognize any phase of the padded family and return its index or None."""
    if len(z) < 260:
        return None
    s, padding = plan(len(z))
    result = _decode(z, padding)
    if result is None:
        return None
    _, index, y = result
    seed = _seed(s)
    for _ in range(1 << (s-1)):
        if y == seed:
            return index
        y = retreat(y)
    return None
