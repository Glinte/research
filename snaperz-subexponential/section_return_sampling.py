"""Exact uniform Catalan section samples and charged first-return labels.

Uniform section inputs need fewer than four sweeps on average. Appending
L ones instead samples a stratum with mean bounded by C_n/C_(n-L)<4^L.
These are distributional bounds, not bounds on a canonical orbit.
"""

import argparse
from collections import Counter
from fractions import Fraction
import json
import random


def _parameters(width, min_ones):
    if (type(width) is not int or type(min_ones) is not int
            or not 1 <= min_ones <= width):
        raise ValueError('integer width >= min_ones >= 1 required')


def clock_bound(width, min_ones=1):
    """C_width/C_(width-min_ones), without constructing either Catalan number."""
    _parameters(width, min_ones)
    result = Fraction(1)
    for j in range(width - min_ones + 1, width + 1):
        result *= Fraction(4 * j - 2, j + 1)
    return result


def censor_bound(width, min_ones, sweep_cap):
    if type(sweep_cap) is not int or sweep_cap < 0:
        raise ValueError('nonnegative integer sweep cap required')
    return min(Fraction(1), clock_bound(width, min_ones) / (sweep_cap + 1))


def uniform_below(rng, bound, work):
    if bound == 1:
        return 0
    bits = (bound - 1).bit_length()
    while True:
        value = rng.getrandbits(bits)
        work['random_draws'] += 1
        work['random_bits'] += bits
        if value < bound:
            return value
        work['rejected_random_draws'] += 1


def rotate_bridge(bridge, work=None):
    """Uniform bridges with m ones and m+1 zeros map (2m+1)-to-one to C_m."""
    if (not bridge or len(bridge) % 2 != 1
            or any(type(b) is not int or b not in (0, 1) for b in bridge)
            or 2 * sum(bridge) != len(bridge) - 1):
        raise ValueError('binary bridge with one more zero than ones required')
    if work is None:
        work = Counter()
    height, minimum, cut = 0, 0, 0
    for i, bit in enumerate(bridge, 1):
        height += 2 * bit - 1
        if height < minimum:
            minimum, cut = height, i
        work['minimum_scan_bits'] += 1
    result, occupancy = [], 0
    size = len(bridge)
    for offset in range(size - 1):
        bit = bridge[(cut + offset) % size]
        if bit:
            occupancy += 1
        else:
            result.append(occupancy)
            occupancy = 0
        work['decode_bits'] += 1
    assert occupancy == 0 and bridge[(cut - 1) % size] == 0
    work['sampled_prefix_coordinates'] += len(result)
    return tuple(result)


def sample_source(width, rng, *, min_ones=1, work=None):
    """Uniform on all Catalan width-n states ending in at least min_ones ones."""
    _parameters(width, min_ones)
    if work is None:
        work = Counter()
    mass, bridge = width - min_ones, []
    ups = mass
    for remaining in range(2 * mass + 1, 0, -1):
        if ups == 0:
            bit = 0
        elif ups == remaining:
            bit = 1
        else:
            bit = int(uniform_below(rng, remaining, work) < ups)
        bridge.append(bit)
        ups -= bit
        work['bridge_bits'] += 1
    source = rotate_bridge(bridge, work) + (1,) * min_ones
    work['appended_coordinates'] += min_ones
    work['samples'] += 1
    return source


def section_return(source, *, direction='inverse', sweep_cap=10000, work=None):
    """Return an exact edge, or a censored record with a strict clock lower bound.

    sweep_cap=None implements the uncapped, almost-surely finite sampler.
    The default and CLI retain an explicit cap. No clock is returned for
    an unfinished first-return computation.
    """
    if direction not in ('forward', 'inverse'):
        raise ValueError('direction must be forward or inverse')
    if sweep_cap is not None and (type(sweep_cap) is not int or sweep_cap < 0):
        raise ValueError('nonnegative integer sweep cap or None required')
    source = tuple(source)
    if not source or source[-1] != 1:
        raise ValueError('nonempty terminal-one Catalan state required')
    if work is None:
        work = Counter()
    mass = 0
    for i, a in enumerate(source, 1):
        if type(a) is not int or a < 0:
            raise ValueError('nonnegative integer coordinates required')
        mass += a
        work['validated_coordinates'] += 1
        if mass < i:
            raise ValueError('Catalan prefix bound failed')
    if mass != len(source):
        raise ValueError('mass must equal width')
    x, elapsed = list(source), 0
    while sweep_cap is None or elapsed < sweep_cap:
        if direction == 'forward':
            for i in range(len(x) - 1):
                if x[i] == 1:
                    x[i], x[i + 1] = 1 + x[i + 1], 0
                elif x[i] >= 2:
                    x[i] -= 1
                    x[i + 1] += 1
        else:
            for i in range(len(x) - 2, -1, -1):
                if x[i] == 0:
                    continue
                if x[i + 1] == 0:
                    x[i], x[i + 1] = 1, x[i] - 1
                else:
                    x[i] += 1
                    x[i + 1] -= 1
        elapsed += 1
        work['return_sweeps'] += 1
        work['return_gates'] += len(x) - 1
        if x[-1] == 1:
            work['completed_returns'] += 1
            return dict(status='complete', source=source, direction=direction,
                        endpoint=tuple(x), clock=elapsed, terminal_visits=1, parity=1)
    work['censored_returns'] += 1
    return dict(status='censored', source=source, direction=direction,
                current_state=tuple(x), elapsed=elapsed, clock_lower_bound=elapsed + 1,
                partial_terminal_visits=0)


def sample_return(width, rng, *, min_ones=1, direction='inverse', sweep_cap=10000, work=None):
    if work is None:
        work = Counter()
    source = sample_source(width, rng, min_ones=min_ones, work=work)
    return section_return(source, direction=direction, sweep_cap=sweep_cap, work=work)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, required=True)
    parser.add_argument('--samples', type=int, default=1)
    parser.add_argument('--min-ones', type=int, default=1)
    parser.add_argument('--direction', choices=('forward', 'inverse'), default='inverse')
    parser.add_argument('--sweep-cap', type=int, default=10000)
    parser.add_argument('--seed', type=int, default=0)
    args = parser.parse_args()
    _parameters(args.width, args.min_ones)
    if args.samples < 1:
        parser.error('positive sample count required')
    failure_bound = censor_bound(args.width, args.min_ones, args.sweep_cap)
    rng, work = random.Random(args.seed), Counter()
    for index in range(args.samples):
        record = sample_return(args.width, rng, min_ones=args.min_ones,
                               direction=args.direction, sweep_cap=args.sweep_cap, work=work)
        print(json.dumps(dict(kind='sample', index=index, **record), sort_keys=True))
    print(json.dumps(dict(kind='summary', width=args.width, min_ones=args.min_ones,
                          expected_clock_upper_bound=str(clock_bound(args.width, args.min_ones)),
                          per_sample_censor_probability_bound=str(failure_bound),
                          work=dict(work)), sort_keys=True))
