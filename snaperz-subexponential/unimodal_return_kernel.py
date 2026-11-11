"""All-suffix return construction from a certified one-run root kernel.

Kernel parameters are a mathematical premise unless obtained from
certify_kernel. Power discovery and certification are explicitly charged.
"""
from dataclasses import dataclass
from math import comb

from snaperz import sweep


def charge(work, key, amount=1):
    if work is not None:
        work[key] = work.get(key, 0)+amount


def nonnegative_word(state):
    result = tuple(state)
    if any(type(x) is not int or x < 0 for x in result):
        raise ValueError('nonnegative integer coordinates required')
    return result


@dataclass(frozen=True, slots=True)
class Kernel:
    removed: int
    plateau: int

    def __post_init__(self):
        if any(type(x) is not int or x < 1 for x in (self.removed, self.plateau)):
            raise ValueError('positive kernel width and plateau required')

    @property
    def base_period(self):
        return 2*self.removed+self.plateau-1

    @property
    def family(self):
        return (2*self.removed-1, self.plateau-1)

    def three_cell_period(self):
        residue = (self.plateau-1) % 5
        if residue == 3:
            return self.base_period+2
        return 2*self.base_period+(2 if residue in (0, 2) else 3)


def certify_kernel(removed, contact_limit, work=None):
    """Find the first contact, then verify the complete descending pile."""
    if any(type(x) is not int or x < 1 for x in (removed, contact_limit)):
        raise ValueError('positive width and contact sweep limit required')
    current = (1,)*removed
    for clock in range(1, contact_limit+1):
        current = sweep(current)
        charge(work, 'kernel_prefix_sweeps')
        charge(work, 'kernel_prefix_gates', removed-1)
        if current[-1]:
            break
    else:
        return {'status': 'contact_limit', 'removed': removed,
                'prefix_sweeps': contact_limit, 'endpoint': current}
    contact = current
    current = current[:-1]+(2, 0)
    for step in range(1, removed):
        current = sweep(current)
        charge(work, 'kernel_falling_sweeps')
        charge(work, 'kernel_falling_gates', removed)
        position = max(i for i, x in enumerate(current) if x)
        charge(work, 'kernel_position_coordinate_budget', removed+1)
        if position != removed-1-step:
            return {'status': 'rejected', 'removed': removed, 'first_contact': clock,
                    'failed_fall': step, 'endpoint': current,
                    'rightmost_position': position}
    assert current == (removed+1,)+(0,)*removed
    return {'status': 'certified', 'kernel': Kernel(removed, clock),
            'first_contact_state': contact, 'endpoint': current}


class PowerOracle:
    """Literal finite-cycle discovery on queried smaller words, with a cap."""
    def __init__(self, work=None, sweep_limit=1000000):
        if type(sweep_limit) is not int or sweep_limit < 0:
            raise ValueError('nonnegative cumulative sweep budget required')
        self.work = {} if work is None else work
        self.limit, self.spent = sweep_limit, 0

    def step(self, state, kind):
        if self.spent >= self.limit:
            raise RuntimeError('smaller-sweep construction budget exhausted')
        self.spent += 1
        charge(self.work, 'smaller_sweeps')
        charge(self.work, kind)
        charge(self.work, 'smaller_gates', max(0, len(state)-1))
        return sweep(state)

    def power(self, state, count):
        current = nonnegative_word(state)
        if type(count) is not int or count < 0:
            raise ValueError('nonnegative power required')
        charge(self.work, 'power_queries')
        if len(current) <= 1:
            return current, count*current[0] if current else 0
        seen, orbit, prefix = {}, [], [0]
        while len(orbit) < count:
            if current in seen:
                start = seen[current]
                period = len(orbit)-start
                laps, rest = divmod(count-start, period)
                visits = prefix[start+rest]+laps*(prefix[-1]-prefix[start])
                charge(self.work, 'power_cycles_discovered')
                charge(self.work, 'power_ticks_skipped', count-len(orbit))
                return orbit[start+rest], visits
            seen[current] = len(orbit)
            orbit.append(current)
            charge(self.work, 'power_states_stored')
            prefix.append(prefix[-1]+current[-1])
            current = self.step(current, 'power_sweeps')
        return current, prefix[-1]

    def inject(self, state, count):
        current = nonnegative_word(state)
        if not current or type(count) is not int or count < 0:
            raise ValueError('nonempty word and nonnegative injection count required')
        explicit, visits = min(count, len(current)-1), 0
        for _ in range(explicit):
            visits += current[-1]
            current = self.step((current[0]+1,)+current[1:], 'injection_sweeps')
        remaining = count-explicit
        visits += remaining*current[-1]+remaining*(remaining-1)//2
        charge(self.work, 'injection_ticks_skipped', remaining)
        return current[:-1]+(current[-1]+remaining,), visits


def raw_return(kernel, reduced, oracle=None):
    """Endpoint, clock and pre-step terminal sum of one raw section return.

    The source is (reduced[0]+R,0^R,reduced[1:]). No source states are
    materialized. Kernel authenticity is a premise of this constructor.
    """
    x = nonnegative_word(reduced)
    if not x or x[0] < 1:
        raise ValueError('positive head required')
    if oracle is None:
        oracle = PowerOracle()
    r, length, a = kernel.removed, kernel.plateau, x[0]
    z0, count0 = oracle.power(x[1:], r-1)
    u, count1 = oracle.inject((0,)+z0, a)
    v, count2 = oracle.power(u, length-1)
    tail, count3 = oracle.power(v[1:], r)
    visits = (count0+count1+count2+count3 if len(x) >= 2
              else a*(a-1)//2+length*a)
    charge(oracle.work, 'section_returns')
    return {'endpoint': (v[0],)+tail, 'clock': a+2*r+length-2,
            'terminal_sum': visits}


def count_canonical(kernel, residual_width, oracle=None, return_limit=None):
    """Complete conditional counter; construction caps are never periods."""
    m = residual_width
    if type(m) is not int or m < 1:
        raise ValueError('positive residual width required')
    if return_limit is None:
        return_limit = comb(2*m, m)//(m+1)
    if type(return_limit) is not int or return_limit < 1:
        raise ValueError('positive section-return limit required')
    if oracle is None:
        oracle = PowerOracle()
    root = (m,)+(0,)*(m-1)
    current, clock, visits = root, 0, 0
    for count in range(1, return_limit+1):
        edge = raw_return(kernel, current, oracle)
        current = edge['endpoint']
        clock += edge['clock']
        visits += edge['terminal_sum']
        if current == root:
            n = kernel.removed+m
            return {'status': 'complete', 'width': n, 'period': clock,
                    'terminal_visits': visits, 'returns': count,
                    'pulses': (1+(visits & 1))*clock-n+1}
    return {'status': 'return_limit', 'returns': return_limit,
            'partial_clock': clock, 'partial_terminal_visits': visits,
            'endpoint': current}
