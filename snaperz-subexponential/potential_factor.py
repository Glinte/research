"""Exact finite diagnostics for permutation clocks modulo state potentials.

All routines consume explicit finite tables. They do not construct a
Snaperz quotient or its cycle means without enumerating the input domain.
The all-width isolated-cycle theorem is in potential-factor-obstruction.md.
"""

from collections import Counter
from fractions import Fraction
from functools import reduce
from math import gcd

from joint_factor_obstruction import factor_statistics, validate_permutations


def permutation_cycles(permutation):
    """Disjoint cycles of a supplied nonempty permutation, in index order."""
    validate_permutations([permutation], len(permutation))
    seen = set()
    for start in range(len(permutation)):
        if start in seen:
            continue
        cycle, at = [], start
        while at not in seen:
            seen.add(at)
            cycle.append(at)
            at = permutation[at]
        assert at == start
        yield cycle


def rational_weights(weights, size):
    if len(weights) != size or any(type(x) not in (int, Fraction) for x in weights):
        raise ValueError('one exact integer or Fraction weight per state required')
    return [Fraction(x) for x in weights]


def cycle_means(permutation, weights):
    """Average clock on the cycle through each input state, exactly."""
    weights = rational_weights(weights, len(permutation))
    result = [None]*len(permutation)
    for cycle in permutation_cycles(permutation):
        mean = sum((weights[i] for i in cycle), Fraction())/len(cycle)
        for i in cycle:
            result[i] = mean
    return result


def mean_level_bound(means):
    """Necessary uniform-fibre bound when cycle means must be retained."""
    if not means:
        raise ValueError('a nonempty list of exact cycle means required')
    means = rational_weights(means, len(means))
    counts = Counter(means)
    divisor = reduce(gcd, counts.values())
    return {'states': len(means), 'mean_classes': len(counts),
            'fibre_size_divides': divisor,
            'minimum_factor_states': len(means)//divisor,
            'mean_levels': [{'mean': str(mean), 'states': count}
                            for mean, count in sorted(counts.items())]}


def potential_certificate(permutation, weights, labels, integral=False):
    """Find c(x)=w(phi(x))+H(x)-H(Fx), or reject the supplied factor.

    Rational w exists precisely when cycle means agree within every
    representation fibre. Integer w additionally requires d*mean to be
    integral on each quotient cycle of length d. H may be rational in
    either case. For integer c and integer w the constructed H is integer.
    """
    weights = rational_weights(weights, len(permutation))
    if len(labels) != len(permutation):
        raise ValueError('one factor label per input state required')
    factor_statistics([permutation], labels)
    ids = {}
    phi = [ids.setdefault(label, len(ids)) for label in labels]
    quotient, means = [None]*len(ids), [None]*len(ids)
    input_means = cycle_means(permutation, weights)
    for i, q in enumerate(phi):
        quotient[q] = phi[permutation[i]]
        if means[q] is not None and means[q] != input_means[i]:
            raise ValueError('different cycle means share a factor state')
        means[q] = input_means[i]

    clock = list(means)
    if integral:
        clock = [Fraction()]*len(ids)
        for cycle in permutation_cycles(quotient):
            total = len(cycle)*means[cycle[0]]
            if total.denominator != 1:
                raise ValueError('quotient cycle total is not integral')
            clock[cycle[0]] = total

    potential = [None]*len(permutation)
    for cycle in permutation_cycles(permutation):
        running = Fraction()
        for i in cycle:
            potential[i] = running
            running += clock[phi[i]]-weights[i]
        assert running == 0
    result = {'labels': phi, 'quotient': quotient, 'clock': clock,
              'potential': potential, 'integral_clock': integral}
    verify_potential_certificate(permutation, weights, result)
    return result


def verify_potential_certificate(permutation, weights, certificate):
    """Check every autonomous update and clock identity directly."""
    size = len(permutation)
    weights = rational_weights(weights, size)
    validate_permutations([permutation], size)
    phi, quotient = certificate['labels'], certificate['quotient']
    clock, potential = certificate['clock'], certificate['potential']
    if (len(phi) != size or len(potential) != size
            or len(clock) != len(quotient)
            or set(phi) != set(range(len(quotient)))):
        raise ValueError('incorrect certificate shape')
    validate_permutations([quotient], len(quotient))
    clock = rational_weights(clock, len(quotient))
    potential = rational_weights(potential, size)
    if certificate['integral_clock'] and any(x.denominator != 1 for x in clock):
        raise ValueError('integer clock was required')
    for i in range(size):
        if phi[permutation[i]] != quotient[phi[i]]:
            raise ValueError('incorrect factor update')
        if weights[i] != clock[phi[i]]+potential[i]-potential[permutation[i]]:
            raise ValueError('incorrect potential identity')
    return True
