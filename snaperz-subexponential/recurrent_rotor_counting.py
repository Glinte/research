"""Conditional recurrent readout and an autonomous-clock necessary filter.

This module does not construct or certify a Snaperz rotor simulation.
See recurrent-rotor-counting.md for the precise promises.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm

from arrival_threshold import SwitchGraph
from rotor_pair import fixed_mass_gate
from rotor_period import recurrent_port_rates
from rotor_register import path_register


@dataclass(frozen=True)
class PortObservable:
    even: tuple[int, ...]
    odd: tuple[int, ...]

    def __post_init__(self):
        if (not self.even or len(self.even) != len(self.odd)
                or any(type(w) is not int for w in self.even + self.odd)):
            raise ValueError('equal nonempty integer coefficient tuples required')

    def rate(self, rates):
        if len(rates) != len(self.even):
            raise ValueError('observable and graph dimensions must agree')
        return sum(((a+b)*f for a, b, f in zip(self.even, self.odd, rates)),
                   Fraction(0))

    def evaluate(self, even_counts, odd_counts):
        if len(even_counts) != len(self.even) or len(odd_counts) != len(self.odd):
            raise ValueError('observable and count dimensions must agree')
        return sum(a*c+b*d for a, b, c, d in
                   zip(self.even, self.odd, even_counts, odd_counts))


def count_if_faithful(n, graph, root_marker, section_marker):
    """Read p,v,epsilon,T under the stated indefinite faithfulness promise.

    Marker identities may include telescoping boundary-memory potentials.
    Arithmetic inconsistency rejects the promise; passing is NOT proof of
    that promise. No initializer, decoder, or simulation certificate is
    inferred by this function.
    """
    if type(n) is not int or n < 1:
        raise ValueError('positive integer width required')
    rates = recurrent_port_rates(graph)
    rho, sigma = root_marker.rate(rates), section_marker.rate(rates)
    if rho <= 0:
        raise ValueError('root rate must be positive')
    p, v = 1/rho, sigma/rho
    if p.denominator != 1 or v.denominator != 1:
        raise ValueError('period and section count must be integral')
    p, v = int(p), int(v)
    if not 1 <= v <= p:
        raise ValueError('section count must lie between one and the period')
    if (n <= 2 and p != n) or (n >= 3 and p <= n):
        raise ValueError('period violates known canonical lower bounds')
    epsilon = 0 if n == 1 else v % 2
    return {'status': 'conditional_on_faithfulness',
            'faithfulness_verified': False, 'width': n,
            'period': p, 'section_visits': v, 'epsilon': epsilon,
            'pulses': (1+epsilon)*p-n+1,
            'root_rate': rho, 'section_rate': sigma,
            'complete_memory_period': lcm(*(f.denominator for f in rates)),
            'reachable_switches': sum(f != 0 for f in rates)}


def required_clock_part(n, p):
    """Least Q such that p | lcm(n,M) iff Q | M, without factoring.

    This is a necessary condition only for the affine-data-charge and
    autonomous-clock interface. A passing period is not a construction.
    """
    if type(n) is not int or n < 1 or type(p) is not int or p < 1:
        raise ValueError('positive integer width and period required')
    r = p // gcd(p, n)
    while (factor := gcd(p // r, r)) != 1:
        r *= factor
    return r


def clock_period_filter(n, p, module_periods=()):
    periods = tuple(module_periods)
    if any(type(m) is not int or m < 1 for m in periods):
        raise ValueError('positive integer module periods required')
    required = required_clock_part(n, p)
    combined = lcm(*periods)
    return {'width': n, 'period': p, 'combined_clock_period': combined,
            'required_clock_divisor': required,
            'passes_necessary_condition': combined % required == 0,
            'simulation_constructed': False}


def pair_with_autonomous_clock(mass, clock_period):
    """Sharp lcm control: a unary positive pair followed by one clock.

    This is an isolated pair of conserved total `mass`, not a canonical
    sweep of that width.
    Pair code a is the prefix-of-ones mask with a-1 bits, 1 <= a <= mass.
    Both pair exits invoke the independent clock once, then exit at -1.
    """
    if type(clock_period) is not int or clock_period < 1:
        raise ValueError('positive integer clock period required')
    data = path_register(mass)
    size = len(data.even)
    clock = fixed_mass_gate(clock_period).graph if clock_period > 1 else None
    onward = size if clock is not None else -1
    even = [v if v >= 0 else onward for v in data.even]
    odd = [v if v >= 0 else onward for v in data.odd]
    if clock is not None:
        even.extend(v+size if v >= 0 else -1 for v in clock.even)
        odd.extend(v+size if v >= 0 else -1 for v in clock.odd)
    return SwitchGraph(tuple(even), tuple(odd), start=size-1)
