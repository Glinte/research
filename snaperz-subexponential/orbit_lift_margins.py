"""Polynomial-width reversible filter collisions with linear side margins.

See orbit-lift-margins.md. The plan is symbolic even if the width is
large. Every listed parameter gives a different collision at the same
canonical anchor, and at most one of the candidates is canonical.
"""

from math import gcd, lcm

from balanced_block_filters import _orbit


def _merge(a, b, m, n):
    """Combine two consistent residues a mod m and b mod n."""
    d = gcd(m, n)
    if (b-a) % d:
        raise ValueError("inconsistent residues")
    k = (b-a)//d * pow(m//d, -1, n//d)
    return (a+k*m) % lcm(m, n)


def margin_plan(automaton, n):
    """List collision parameters as a range, in work polynomial in q+log n."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    if not automaton.reversible:
        raise ValueError("both binary transitions must be permutations")
    if n < 320*automaton.size**4:
        raise ValueError("width below the universal bound")

    x, y = automaton.one, automaton.zero
    m = tuple(y[j] for j in x)
    row, _, alpha = _orbit(x, automaton.start)
    t = row[n % alpha]
    beta = _orbit(m, t)[2]
    row, _, gamma = _orbit(y, t)
    f = row[n % gamma]
    delta = _orbit(x, f)[2]
    epsilon = _orbit(m, f)[2]

    unit = 6*lcm(alpha, beta, gamma, gcd(delta, epsilon))
    c = n//(2*unit)*unit
    d = lcm(gamma, delta)
    r = _merge(0, c, 2*beta, epsilon)
    r = _merge(r, c//3, lcm(2*beta, epsilon), d)
    step = lcm(2*beta, epsilon, d)
    lo, hi = (3*c+7)//8, 5*c//12
    start = lo+(r-lo) % step
    count = (hi-start)//step+1
    return dict(c=c, output=f, parameters=range(start, hi+1, step),
                count=count, periods=(alpha, beta, gamma, delta, epsilon))


def _ramp(d, a):
    """A^(a-1) R_d."""
    return (d-a+1,)+(1,)*(a-1)+(0,)*(d-a)


def margin_word(n, c, h=None):
    """Construct the common anchor if h is omitted, else one collision."""
    if any(type(x) is not int or x <= 0 or x % 2 for x in (n, c)) or 2*c > n:
        raise ValueError("positive even c <= n/2 and even width required")
    if h is None:
        return _ramp(n, c)
    if type(h) is not int or h % 2 or 8*h < 3*c or 12*h > 5*c:
        raise ValueError("even parameter in [3c/8,5c/12] required")
    return _ramp(n-2*h, c-2*h)+_ramp(2*h, c-h)
