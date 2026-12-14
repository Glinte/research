"""A constant-input circuit giving superquadratic base-four divider periods."""

from typing import NamedTuple

TAIL = tuple(map(int, "000030302001"))
LONG_TAIL = tuple(map(int, "22223011001010200001"))


class Parameters(NamedTuple):
    length: int
    period: int
    pulses: int


def drive(state, bit, ticks=64):
    """Literal forward digits under one fixed input, with last-rank count."""
    count = 0
    for _ in range(ticks):
        hits = tuple(int(a == 3) for a in state)
        count += hits[-1]
        state = tuple((a-b) % 4 for a, b in zip(state, (bit,)+hits))
    return state, count


def certificate(tail=TAIL, ticks=64):
    """Rows (state, zero count, one count) in active order, checking idle returns."""
    state = tail
    rows = []
    while True:
        idle, a = drive(state, 0, ticks)
        if idle != state:
            raise ValueError("the zero drive moved the state")
        active, b = drive(state, 1, ticks)
        rows.append((state, a, b))
        state = active
        if state == tail:
            return rows


def lift(digits):
    """Expand each data digit into eight, then adjoin the twelve-digit clock."""
    return tuple(x for a in digits for x in (2,)*7+(a,))+TAIL


def long_lift(digits):
    """Expand sixteenfold. Use a nonempty odd-pulse seed for iteration."""
    return tuple(x for a in digits for x in (2,)*15+(a,))+LONG_TAIL


def iterate(k, digits=()):
    """Construct the actual string. Its length grows as 8**k."""
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    for _ in range(k):
        digits = lift(digits)
    return digits


def count(k, source=(0, 1, 1)):
    """Count k lifts of a given odd-pulse source without constructing them."""
    n, p, m = source
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    if m % 2 == 0:
        raise ValueError("odd source count required")
    a = 1 << (3*k)
    b = 1 << (11*k)
    c = 3**k
    return Parameters(a*n+12*((a-1)//7), b*p, c*m+596*((b-c)//2045)*p)


def long_count(k, source=(1, 4, 1)):
    """Count k lifts with the 256-tick circuit."""
    n, p, m = source
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    if n < 1 or p % 2 or not m % 2:
        raise ValueError("nonempty source with even period and odd count required")
    a = 1 << (4*k)
    b = 1 << (18*k)
    c = (-39)**k
    return Parameters(a*n+20*((a-1)//15), b*p, c*m+61525*((b-c)//262183)*p)


# Alternating active and idle blocks visit the full orbit of this tail.
ALTERNATING_TAIL = tuple(map(int, "30310022200002000001000000"))


def alternating_certificate(tail=ALTERNATING_TAIL, ticks=1024):
    """Check that the alternating orbit is closed under both block maps.

    Each row contains (start, state after ones, idle count, active count).
    The idle count starts at the state *after* the ones. Its successor is
    the start of the next row.
    """
    from divider_order import _output, _planes

    def block(state, bit):
        word = bit*((1 << ticks)-1)
        end = []
        for digit in state:
            end.append((digit-word.bit_count()) % 4)
            word = _output(digit, *_planes(ticks, word))
        return tuple(end), word.bit_count()

    seen = set()
    rows = []
    x = tail
    while x not in seen:
        seen.add(x)
        y, active = block(x, 1)
        z, idle = block(y, 0)
        rows.append((x, y, idle, active))
        x = z
    if x != tail or seen != {row[1] for row in rows}:
        raise ValueError("the alternating orbit is not closed under each input")
    return rows


def alternating_lift(digits):
    """Expand a nonempty odd-pulse seed and add the 1024-tick tail."""
    return tuple(x for a in digits for x in (2,)*31+(a,))+ALTERNATING_TAIL


def alternating_count(k, source=(1, 4, 1)):
    """Count k lifts with the alternating clock without expanding a word."""
    n, p, m = source
    if type(k) is not int or k < 0:
        raise ValueError("nonnegative number of lifts required")
    if n < 1 or p % 2 or not m % 2:
        raise ValueError("nonempty source with even period and odd count required")
    a = 1 << (5*k)
    b = 1 << (23*k)
    c = (-279)**k
    return Parameters(a*n+26*((a-1)//31), b*p, c*m+2094980*((b-c)//(2**23+279))*p)


if __name__ == "__main__":
    for tail, ticks, counter in ((TAIL, 64, count), (LONG_TAIL, 256, long_count)):
        table = certificate(tail, ticks)
        print(len(table), sum(a for _, a, _ in table), sum(b for _, _, b in table))
        for k in range(6):
            print(counter(k))
