"""Binary-time ordinary random access, including exact terminal-one prefix sums."""

from collections import Counter
from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from four_cell_dynamics import section_at, section_prefix, section_return
from frontier_boxes import count as box_count
from frontier_carrier_jump import by_box, seek
from frontier_rotation import _visits, decode, step


@dataclass(frozen=True)
class Observation:
    endpoint: tuple
    terminal_ones: int
    head_one_returns: int


def potential(w):
    """Boundary term from shortening the terminal observable."""
    y, value = (), 0
    for i in reversed(range(1, len(w))):
        y = (w[i],) + inverse_sweep(y)
        if i <= len(w)-3:
            value += int(y[-1] == 1)
    return value+int(inverse_sweep(y)[-1] == 1)


def finish(w, time, visits, returns, maximum):
    """Complete a bounded number of sections and a partial final section."""
    work = Counter()
    z = decode(w)
    for _ in range(maximum+1):
        visits += section_prefix(z, min(time, z[0]+1), work)
        if time <= z[0]:
            return Observation(section_at(z, time, work), visits, returns)
        z, clock = section_return(z, work)
        returns += 1
        time -= clock
    raise AssertionError("bounded tail of random access did not finish")


def spaced_at(source, time):
    """Query a frontier_spaced.Spaced object at ordinary sweep time."""
    if type(time) is not int or time < 0:
        raise ValueError("nonnegative integer time required")
    k = source.k

    def price(t, h):
        return (k+2)*(3*t+h)

    result = seek(source.carrier, source.boxes, time, price)
    y = result.state
    w = type(source)(k, y[1:], y[0]).code()
    elapsed = price(result.ticks, result.popped)
    visits = 2*result.ticks+result.idles+potential(source.code())-potential(w)
    return finish(w, time-elapsed, visits, result.ticks*(k+1), k)


def boxes_at(code, time):
    """Query any code in frontier_boxes.count at ordinary sweep time."""
    if type(time) is not int or time < 0:
        raise ValueError("nonnegative integer time required")
    w = tuple(code)
    lap = box_count(w)
    q = len(w)-2
    periods, time = divmod(time, lap.period)
    visits, returns = periods*lap.terminal_ones, periods*lap.section_returns
    if w[-1] not in (0, 2) or (w[-2] == 0 and max(w[:-3]) == 2):
        return finish(w, time, visits, returns, q*(q+1))

    # Reach a positive pop. The mask can skip fewer than q slots.
    for _ in range(q):
        if w[0] != 2:
            break
        if time < 4:
            return finish(w, time, visits, returns, 0)
        visits += _visits(w)
        returns += 1
        time -= 4
        w = step(w)

    x = tuple(a-2 for a in w[:-3]) + (w[-2],)
    labels = tuple(1+(u-1) % 2 if u else 0 for u in x)
    indices = [j for j, a in enumerate(labels) if a]
    boxes = tuple((x[j]-1)//2 for j in indices)
    m = len(boxes)
    costs = [0]
    for j, following in zip(indices, indices[1:]+[q]):
        # Price one active step and the following zero slots.
        costs.append(costs[-1]+4*(following-j)+labels[j])

    def price(t, h):
        return costs[-1]*(t//m)+costs[t % m]+2*h

    c = w[-1]//2
    result = seek(c, boxes, time, price)
    charges = by_box((c,) + boxes, result)
    for j, (pickups, drops, idles) in zip(indices, charges):
        visits += 2*pickups+drops+2*idles*int(labels[j] == 2)

    # At block boundaries the new mask begins with an active position.
    turns, rem = divmod(result.ticks, m)
    shift = indices[rem]
    returns += q*turns+shift
    labels = labels[shift:] + labels[:shift]
    values = iter(result.state[1:])
    x = tuple(tag+2*next(values) if tag else 0 for tag in labels)
    end = tuple(v+2 for v in x[:-1]) + (0, x[-1], 2*result.state[0])
    visits += potential(w)-potential(end)
    return finish(end, time-price(result.ticks, result.popped), visits, returns, q)
