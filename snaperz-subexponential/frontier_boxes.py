"""Full ordinary lap weights with code (a_1,...,a_i,0,e,f), i>=2, a_j>=2."""

from math import gcd

from frontier_carrier import count as carrier_count
from frontier_rotation import Count, _length, _visits, step


def transition(x, f):
    """Update the shifted queue and last entry by one head-one return."""
    a = x[0]
    b, g = a, f
    if a:
        g = (2-f) % (a+f)
        b = a+f-g
    return x[1:] + (b,), g


def count(code):
    """Primitive ordinary period and terminal-one visits, polynomial in bit size."""
    w = tuple(code)
    if (len(w) < 5 or any(type(a) is not int or a < 0 for a in w)
            or w[-3] or min(w[:-3]) < 2):
        raise ValueError("require (a_1,...,a_i,0,e,f) with i>=2, a_j>=2, e,f>=0")
    x = tuple(a-2 for a in w[:-3]) + (w[-2],)
    f = w[-1]
    if f not in (0, 2) or not any(x):
        # The support rotates, and positive labels rotate on each active pop.
        # A complete return takes at most |x|*(|x|+1) section steps.
        z, clock, ones = w, 0, 0
        for i in range(1, len(x)*(len(x)+1)+1):
            clock += z[0]+2
            ones += _visits(z)
            z = step(z)
            if z == w:
                return Count(clock, ones, i, "boxes rotation")
        raise AssertionError("bounded rotation did not close")

    labels = tuple(1+(a-1) % 2 if a else 0 for a in x)
    boxes = tuple((a-1)//2 for a in x if a)
    m = len(boxes)
    mass = sum(boxes) + f//2
    lap = carrier_count(f//2, boxes)
    d = _length(labels)
    active = sum(a > 0 for a in labels[:d])
    copies = lap.length//gcd(lap.length, active)
    returns = copies*d
    ticks = copies*active
    periods = ticks//lap.length
    pickups = periods*lap.pickups
    idles = periods*lap.idles
    # Sum the carrier equations on the lap. For the clock, use the
    # first moment of the box occupancies. Idle counts are uniform
    # across active positions by conservation of each box separately.
    units, rem = divmod(ticks*mass-pickups, m)
    double, extra = divmod(idles*labels.count(2), m)
    if rem or extra:
        raise AssertionError("carrier conservation failed")
    clock = 4*returns + copies*sum(labels[:d]) + 2*units
    return Count(clock, 3*pickups+2*double, returns, "boxes carrier")
