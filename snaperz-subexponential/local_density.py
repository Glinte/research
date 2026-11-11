"""Uniform nearest-neighbor charges and finite-support rank certificates.

These are spatial sums for the one prescribed sweep, not independent
gate invariants or canonical-orbit classifiers.
"""

from collections import Counter
from itertools import chain
from math import comb

from snaperz import sweep


def bounded_words(width, mass):
    """All nonnegative words of this width and total mass at most mass."""
    if width == 0:
        yield ()
        return
    for value in range(mass+1):
        for tail in bounded_words(width-1, mass-value):
            yield (value,)+tail


def profile(state, support):
    """Non-vacuum window multiplicities on the zero-padded finite line."""
    padded = (0,)*(support-1)+tuple(state)+(0,)*(support-1)
    return Counter(window for i in range(len(padded)-support+1)
                   if any(window := padded[i:i+support]))


def nearest_charge(state, density):
    padded = (0,)+tuple(state)+(0,)
    return sum(density(a, b) for a, b in zip(padded, padded[1:]))


def nearest_probes(cap):
    """A polynomial family of genuine Catalan transitions proving the theorem."""
    if type(cap) is not int or cap < 3:
        raise ValueError('mass cap at least three required')
    for mass in range(2, cap+1):
        state = (mass,)+(0,)*(mass-1)
        for _ in range(mass-1):
            following = sweep(state)
            yield 'expansion', state, following
            state = following
        assert state == (1,)*mass
    state = (2, 0, 1)
    for _ in range(2):
        following = sweep(state)
        yield 'separation', state, following
        state = following
    assert state == (3, 0, 0)
    for mass in range(2, cap+1):
        for a in range(1, mass):
            b = mass-a
            before = (a+1, 0, b-1)+(0,)*(mass-3) if mass >= 3 else (2, 0)
            after = (a, b)+(0,)*(mass-2)
            assert sweep(before) == after
            yield 'merge', before, after


def nearest_certificate(cap, density, *, modulus=None):
    """Check a supplied density and return an actual violated transition.

    Values must use exact arithmetic (integers/rationals, or integers
    modulo the supplied modulus). Floating-point near-equalities are not
    a substitute for the exact zero tests in this certificate.
    """
    if modulus is not None and (type(modulus) is not int or modulus < 2):
        raise ValueError('modulus must be an integer at least two')
    reduce = (lambda x: x) if modulus is None else (lambda x: x % modulus)
    if reduce(density(0, 0)) != 0:
        raise ValueError('the vacuum density must be zero')
    if type(cap) is not int or cap < 3:
        raise ValueError('mass cap at least three required')
    coefficient = density(1, 1)
    gauge = tuple(density(0, a) for a in range(cap+1))
    violations = []
    for a in range(cap+1):
        for b in range(cap-a+1):
            error = reduce(density(a, b)-(a*coefficient+gauge[b]-gauge[a]))
            if error:
                violations.append((a, b, error))
    witness, defect, count, gates = None, 0, 0, 0
    for kind, before, after in nearest_probes(cap):
        error = reduce(nearest_charge(after, density)-nearest_charge(before, density))
        if error and witness is None:
            witness = {'kind': kind, 'before': before, 'after': after, 'defect': error}
        if modulus is None:
            defect = max(defect, abs(error))
        count += 1
        gates += len(before)-1
    assert bool(violations) == (witness is not None)
    return {'mass_cap': cap, 'mass_coefficient': coefficient, 'gauge': gauge,
            'is_mass_plus_gauge': not violations,
            'normal_form_violations': violations, 'first_witness': witness,
            'maximum_probe_defect': defect if modulus is None else None,
            'equal_mass_separation_bound': 14*cap*defect if modulus is None else None,
            'probes': count, 'probe_verification_gates': gates}


def modular_rank_certificate(support, cap, width=None):
    """Independent GF(2) transition rows with a known mass/gauge nullspace.

    A full rank is a certificate over F_2, and also over Q or R by an odd
    integer minor. Failure to reach that rank is inconclusive for larger
    mass caps or other test widths. Witness inputs are retained for replay.
    """
    if any(type(a) is not int or a < 1 for a in (support, cap)):
        raise ValueError('positive support and mass cap required')
    if width is None:
        width = support+2
    if type(width) is not int or width < 1:
        raise ValueError('positive test width required')
    keys = list(bounded_words(support, cap))
    keys.remove((0,)*support)
    index = {word: i for i, word in enumerate(keys)}
    vertices = comb(cap+support-1, support-1)
    target = len(keys)-vertices
    pivots, witnesses, tested, gates = {}, [], 0, 0
    for state in bounded_words(width, cap):
        following = sweep(state+(0,))
        row = 0
        for word, count in chain(profile(state, support).items(),
                                 profile(following, support).items()):
            if count % 2:
                row ^= 1 << index[word]
        while row:
            pivot = row.bit_length()-1
            if pivot not in pivots:
                pivots[pivot] = row
                witnesses.append(state)
                break
            row ^= pivots[pivot]
        tested += 1
        gates += width
        if len(pivots) == target:
            break
    assert len(pivots) <= target
    return {'support': support, 'mass_cap': cap, 'test_width': width,
            'density_coordinates': len(keys), 'debruijn_vertices': vertices,
            'rank': len(pivots), 'target_rank': target,
            'mass_and_gauge_only': len(pivots) == target,
            'independent_inputs': witnesses, 'tested_inputs': tested,
            'source_gates': gates}
