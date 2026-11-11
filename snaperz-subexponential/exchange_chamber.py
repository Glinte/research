"""An all-width rotation chamber for the exchange operator E."""

from math import comb

from binary_exchange_inverse import positive_word


def offsets(width):
    if type(width) is not int or width < 2:
        raise ValueError('integer width at least two required')
    return (width - 1,) + (width - 2,) * (width - 2) + (0,)


def encode(word):
    u = tuple(word)
    if any(type(a) is not int or a < 0 for a in u):
        raise ValueError('nonnegative integer rotation coordinates required')
    return tuple(a + b for a, b in zip(u, offsets(len(u))))


def decode(state):
    x = positive_word(state)
    u = tuple(a - b for a, b in zip(x, offsets(len(x))))
    if min(u) < 0:
        raise ValueError('state is outside the exchange rotation chamber')
    return u


def primitive_period(word):
    u = tuple(word)
    encode(u)
    return next(d for d in range(1, len(u) + 1)
                if len(u) % d == 0 and u == u[:d] * (len(u) // d))


def advance(state, duration):
    """Endpoint, exchange-head clock and E-boundary terminal-one count."""
    u = decode(state)
    if type(duration) is not int or duration < 0:
        raise ValueError('nonnegative integer exchange duration required')
    n = len(u)
    laps, remainder = divmod(duration, n)
    head_sum = laps * (n * (n - 1) + sum(u)) + remainder * (n - 1) + sum(u[:remainder])
    terminals = u[-1:] + u[:-1]
    visits = laps * sum(a == 1 for a in u) + sum(a == 1 for a in terminals[:remainder])
    return dict(endpoint=encode(u[remainder:] + u[:remainder]), elapsed=duration,
                exchange_clock=head_sum, terminal_visits=visits, terminal_parity=visits % 2,
                period=primitive_period(u))


def period_census(width, mass):
    """Primitive E-period census for the chamber at this width and mass."""
    threshold = sum(offsets(width))
    if type(mass) is not int or mass < 0:
        raise ValueError('nonnegative integer mass required')
    surplus, answer = mass - threshold, {}
    if surplus < 0:
        return answer
    for d in range(1, width + 1):
        if width % d or surplus % (width // d):
            continue
        total = comb(surplus // (width // d) + d - 1, d - 1)
        total -= sum(e * count for e, count in answer.items() if d % e == 0)
        if total:
            answer[d] = total // d
    return answer
