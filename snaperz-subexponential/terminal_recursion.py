"""Contract stopped-marker chains using the terminal threshold involutions."""

from peak_gap_code import descend
from peak_gap_terminal import Thresholds, lift, reverse, slack
from reflection_bridge import contact_reflection_diagonal


def marker_direct(v, s):
    """Reference walk from L_s(v) up to and including the first drop."""
    if s < slack(v):
        raise ValueError("insufficient surplus")
    u = lift(v, s)
    length = 0
    while True:
        u, drop = descend(u)
        length += 1
        if drop:
            return u, length


def exact_slack(u, table):
    """On slack d, compute R_(j,d,1) E_(j,d) with its threshold weight."""
    if not u:
        return (), 1
    d = slack(u)
    if not u[-1]:
        return contact_reflection_diagonal(u+(0,)*d)[:len(u)], 1
    v, t = table.hit(reverse(u[:-1], d), d, 2)
    return lift(v, d), 1+t


def marker(v, s, table=None):
    """Chain endpoint and length by one smaller threshold-two return at most."""
    if s < slack(v):
        raise ValueError("insufficient surplus")
    if table is None:
        table = Thresholds()
    u = reverse(v, s)
    w, t = exact_slack(u, table)
    return w, t+s-slack(u)


def marker_product(v, s, table=None):
    """The same chain by applying all feasible threshold-one levels in order."""
    if s < slack(v):
        raise ValueError("insufficient surplus")
    if table is None:
        table = Thresholds()
    total = 0
    while slack(v) <= s:
        v, t = table.hit(v, s, 1)
        total += t
        s -= 1
    return v, total
