"""Binary-time random access for the retained carrier, with prefix statistics."""

from dataclasses import dataclass

from frontier_carrier import delete_layer, reduce_minimum, restore_layer, tick


def last_true(limit, predicate):
    """Last integer satisfying a monotone test on 0..limit, assuming zero works."""
    low, high = 0, limit+1
    while low+1 < high:
        mid = (low+high)//2
        if predicate(mid):
            low = mid
        else:
            high = mid
    return low


def moment(y):
    return sum(i*v for i, v in enumerate(y[1:]))


def units(start, end, ticks, idles):
    """Sum the values of the box popped at each tick."""
    q = len(start)-1
    drops = (ticks-idles+start[0]-end[0])//2
    total = moment(end)-moment(start)+ticks*sum(start)-drops+(q-1)*(end[0]-start[0])
    result, rem = divmod(total, q)
    if rem:
        raise AssertionError("moment identity failed")
    return result


def alternating(y, ticks):
    """Jump over a known nonidle run."""
    q = len(y)-1
    if q % 2:
        ticks %= 2*q
    else:
        turns, ticks = divmod(ticks, q)
        y = (y[0],) + tuple(x+turns*(2*((i+y[0]) % 2)-1) for i, x in enumerate(y[1:]))
    for _ in range(ticks):
        y = tick(y)
    return y


def first_idle(start):
    q = len(start)-1
    ticks = 0
    if q % 2 == 0:
        donors = start[1+start[0]::2]
        ticks = q*min(donors)
    y = alternating(start, ticks)
    for i in range(2*q):
        if y[:2] == (0, 0):
            return ticks+i, y
        y = tick(y)
    if q % 2 == 0:
        raise AssertionError("no idle tick after minimum removal")
    return None


@dataclass(frozen=True)
class Prefix:
    state: tuple
    ticks: int
    idles: int
    popped: int


class IdleProgram:
    def __init__(self, y):
        if y[:2] != (0, 0):
            raise ValueError("idle carrier state required")
        self.mass, self.q = sum(y), len(y)-1
        w, self.minimum = reduce_minimum(y[2:])
        layers = []
        while any(w):
            w, layer = delete_layer(w)
            layers.append(layer)
        self.layers, self.base = tuple(reversed(layers)), w

    def jump(self, count, restore=True):
        """Sum 'count' idle passages, optionally decoding the final state."""
        w = self.base
        length, moved = count, 0
        for layer in self.layers:
            a, p = layer.size, layer.modulus
            shift = a*length-2*moved
            wraps = sum((shift+p-1-x)//p for x in layer.positions)
            if restore:
                marks = tuple(sorted((x-shift) % p for x in layer.positions))
                w = restore_layer(w, type(layer)(a, p, marks))
            length += 2*wraps
            moved += a*wraps
        t = self.minimum
        moved += t*(self.mass*count + (length-count)//2)
        length += self.q*t*count
        if restore:
            w = (0, 0) + tuple(x+t*int(i % 2 == 0) for i, x in enumerate(w))
        return Prefix(w if restore else (), length, count, moved)


def seek(carrier, boxes, budget, price=None):
    """Maximal prefix with price(ticks,popped)<=budget.

    The default price counts ticks. A custom cumulative price must be zero
    initially and increase by at least one per tick on the given trajectory.
    """
    boxes = tuple(boxes)
    if type(carrier) is not int or carrier not in (0, 1):
        raise ValueError("integer carrier bit required")
    if not boxes or any(type(x) is not int or x < 0 for x in boxes):
        raise ValueError("nonempty sequence of nonnegative integer boxes required")
    if type(budget) is not int or budget < 0:
        raise ValueError("budget must be a nonnegative integer")
    if price is None:
        price = lambda ticks, popped: ticks
    start = (carrier,) + boxes
    arrival = first_idle(start)
    before = 0
    moved = 0
    idles = 0
    y = start
    limit = budget
    if arrival is not None:
        initial, idle = arrival
        cost = units(start, idle, initial, 0)
        if price(initial, cost) > budget:
            limit = initial
        else:
            program = IdleProgram(idle)

            def fits(n):
                u = program.jump(n, restore=False)
                return price(initial+u.ticks, cost+u.popped) <= budget

            n = last_true(budget-initial, fits)
            block = program.jump(n)
            before, moved = initial+block.ticks, cost+block.popped
            if price(before+1, moved) > budget:
                return Prefix(block.state, before, n, moved)
            # Consume the next idle. The rest of the passage alternates.
            before += 1
            idles, y = n+1, tick(block.state)
            limit = initial+program.jump(n+1, restore=False).ticks-before

    def prefix(t):
        end = alternating(y, t)
        return Prefix(end, before+t, idles, moved+units(y, end, t, 0))

    def feasible(t):
        u = prefix(t)
        return price(u.ticks, u.popped) <= budget

    return prefix(last_true(limit, feasible))


def by_box(start, result):
    """Return (pickups,drops,idles) for each tagged box on a prefix."""
    q = len(start)-1
    v = result.state[1:]
    r = result.ticks % q
    v = v[-r:] + v[:-r] if r else v
    delta = [y-x for x, y in zip(start[1:], v)]
    # At tag i > 0, drops equal the preceding tag's pickups, except
    # possibly at the final edge with an undelivered carrier.
    relative = [0]
    for i in range(1, q):
        relative.append(relative[-1]-delta[i-1]-int(i == r)*result.state[0])
    drops = (result.ticks-result.idles+start[0]-result.state[0])//2
    base, rem = divmod(drops-sum(relative), q)
    if rem:
        raise AssertionError("tagged-box conservation failed")
    data = []
    for i in range(q):
        d = relative[i]+base
        u = d-delta[i]
        total = result.ticks//q+int(i < r)
        data.append((u, d, total-u-d))
    return tuple(data)
