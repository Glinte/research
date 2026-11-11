"""Arithmetic orbit membership beyond uniform finite-state relations.

The witnesses are two independent silent waves, not canonical states.
Construction of the semilinearity witness uses no factorization or orbit.
"""

from math import gcd, lcm


def natural(value, label):
    if type(value) is not int or value < 0:
        raise ValueError(label + " must be a nonnegative integer")
    return value


def block(parameter, phase=0):
    parameter = natural(parameter, "wave parameter")
    if type(phase) is not int or phase not in (0, 1):
        raise ValueError("only the two explicitly encoded phases are supported")
    if phase == 0:
        return (3, 2) + (0, 1, 2)*parameter + (0, 0, 0)
    return (2, 2) + (2, 0, 1)*parameter + (1, 0, 0)


def period(parameter):
    return 9*natural(parameter, "wave parameter") + 7


def pair(r, s):
    """Return X=B_r B_s and Y=B_r C_s, materializing their full width."""
    first = block(r)
    return first + block(s), first + block(s, 1)


def answer(r, s):
    """Decide membership and give the least nonnegative hitting time."""
    p, q = period(r), period(s)
    divisor = gcd(p, q)
    hit = p * pow(p, -1, q) if divisor == 1 else None
    return dict(same_orbit=divisor == 1, first_hit=hit,
                component_periods=(p, q), primitive_period=lcm(p, q),
                terminal_visits=0, literal_sweeps=0)


def parse_block(word, phase):
    if len(word) < 5 or (len(word) - 5) % 3:
        raise ValueError("word is outside the specified wave language")
    parameter = (len(word) - 5)//3
    if word != block(parameter, phase):
        raise ValueError("word is outside the specified wave language")
    return parameter


def parse_product(word, last_phase):
    word = tuple(word)
    if any(type(a) is not int or a < 0 for a in word):
        raise ValueError("integer occupancies are required")
    height = 0
    for cut, a in enumerate(word, 1):
        height += a - 1
        if height < 0:
            break
        if height == 0:
            return parse_block(word[:cut], 0), parse_block(word[cut:], last_phase)
    raise ValueError("word is outside the specified product language")


def membership(source, target):
    """Exact membership on B_* B_* versus B_* C_*, with parsed boundaries."""
    left = parse_product(source, 0)
    right = parse_product(target, 1)
    if left != right:
        return dict(same_orbit=False, first_hit=None, reason="different component widths")
    return answer(*left)


def horizontal_witness(candidate_period, lower_bound=0):
    """Disprove a candidate common eventual horizontal period D.

    At the same fixed s, membership is false at r and true at r+D.
    The construction can place r beyond any supplied threshold. Its
    constant number of arithmetic operations includes actual bit costs.
    """
    d = natural(candidate_period, "candidate period")
    lower_bound = natural(lower_bound, "lower bound")
    if d == 0:
        raise ValueError("candidate period must be positive")
    q = 63*d + 1
    k = 7 + 9*((4 - d) % 7)
    r = (q*k - 7)//9
    if r < lower_bound:
        r += ((lower_bound - r + 7*q - 1)//(7*q)) * (7*q)
    s = 49*d
    return dict(candidate_period=d, lower_bound=lower_bound, r=r, s=s,
                translated_r=r+d, common_factor=q,
                rejected_periods=(period(r), period(s)),
                accepted_periods=(period(r+d), period(s)),
                rejected_width=3*(r+s)+10, accepted_width=3*(r+d+s)+10)
