"""Exact first-Q returns and finite residue control at thresholds 18 and 64.

Q(b,a,c)=(1,1,b,1,a,c,1).  The constructor proves all 64 unbounded
residue domains modulo four.  It uses only native head-one returns and
the previously certified arithmetic drifts, with no sampled fitting.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import product

from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_symbolic import add, compile_domain, const, multiply


BOUND = 64
INDICES = (1, 3, 4)
IDENTITY = tuple((i, 0) for i in range(3))
WEIGHTS = ('clock', 'visits', 'returns')


def checked_bound(bound):
    if type(bound) is not int or bound not in (18, 64):
        raise ValueError('certified boundary threshold must be 18 or 64')
    return bound


def substitute(polynomial, images):
    """Exact substitution of indexed variables by affine coordinate images."""
    result = {}
    for monomial, coefficient in polynomial.items():
        term = const(coefficient)
        for index in monomial:
            source, offset = images[index]
            term = multiply(term, add({(source,): Fraction(1)}, const(offset)))
        result = add(result, term)
    return result


def apply_affine(transform, point):
    return tuple(point[index] + offset for index, offset in transform)


def compose(after, before):
    return tuple((before[index][0], before[index][1] + offset)
                 for index, offset in after)


@lru_cache(maxsize=None, typed=True)
def compiled_rules(bound=BOUND):
    checked_bound(bound)
    verify_drifts()
    rules, work = {}, Counter()
    for residues in product(range(4), repeat=3):
        pieces, costs = compile_domain(
            ((1, 1), (bound, None), (1, 1), (bound, None), (bound, None), (1, 1)),
            dict(zip(INDICES, residues)), modulus=4, cap=151, use_three=False)
        if len(pieces) != 1:
            raise AssertionError('bulk residue domain did not have one rule')
        piece = pieces[0]
        if (any(piece.tail[i] != (-1, 1) for i in (0, 2, 5))
                or sorted(piece.tail[i][0] for i in INDICES) != list(INDICES)
                or sum(piece.tail[i][1] for i in INDICES) != 0):
            raise AssertionError('bulk return is not a mass-preserving parameter permutation')
        rules[residues] = piece
        work['rules'] += 1
        for key, value in costs.items():
            work[key] = max(work[key], value) if key.startswith('maximum_') else work[key] + value
        for name in WEIGHTS:
            degree = max(map(len, getattr(piece, name)), default=0)
            work['maximum_' + name + '_degree'] = max(work['maximum_' + name + '_degree'], degree)
    return rules, dict(work)


@dataclass
class Controller:
    residues: tuple
    phases: tuple
    prefixes: tuple
    guard: tuple
    shift: tuple
    weights: dict
    residue_period: int


@lru_cache(maxsize=None, typed=True)
def controllers(bound=BOUND):
    checked_bound(bound)
    rules, _ = compiled_rules(bound)
    following, maps = {}, {}
    for residues, piece in rules.items():
        transform = tuple((INDICES.index(piece.tail[i][0]), piece.tail[i][1]) for i in INDICES)
        maps[residues] = transform
        following[residues] = tuple(value % 4 for value in apply_affine(transform, residues))
    if len(set(following.values())) != 64:
        raise AssertionError('residue map is not a permutation')

    result = {}
    for initial in rules:
        residues, transform = initial, IDENTITY
        phases, prefixes, residue_period = [], [], None
        weights = {name: {} for name in WEIGHTS}
        for _ in range(12):
            phases.append(residues)
            prefixes.append(transform)
            images = dict(zip(INDICES, transform))
            for name in WEIGHTS:
                weights[name] = add(weights[name], substitute(getattr(rules[residues], name), images))
            transform = compose(maps[residues], transform)
            residues = following[residues]
            if residues == initial:
                if residue_period is None:
                    residue_period = len(phases)
                if tuple(index for index, _ in transform) == (0, 1, 2):
                    break
        else:
            raise AssertionError('residue and parameter permutation did not close within twelve returns')
        shift = tuple(offset for _, offset in transform)
        if sum(shift) or any(offset % 4 for offset in shift):
            raise AssertionError('invalid controller translation')
        if any(shift) and (len(phases) != residue_period
                           or sum(value < 0 for value in shift) != 1
                           or sum(value > 0 for value in shift) != 1):
            raise AssertionError('unclassified bulk drift')
        if any(shift) and any(substitute(polynomial, tuple((i, d) for i, d in enumerate(shift))) != polynomial
                              for polynomial in weights.values()):
            raise AssertionError('controller weights change along a drift')
        guard = [bound] * 3
        for prefix in prefixes:
            for index, offset in prefix:
                guard[index] = max(guard[index], bound - offset)
        result[initial] = Controller(initial, tuple(phases), tuple(prefixes), tuple(guard),
                                     shift, weights, residue_period)
    return result


def first_return(b, a, c, *, bound=BOUND):
    checked_bound(bound)
    if any(type(value) is not int or value < bound for value in (b, a, c)):
        raise ValueError(f'integer parameters b,a,c>={bound} required')
    return compiled_rules(bound)[0][b % 4, a % 4, c % 4].apply((1, b, 1, a, c, 1))


def construction_report(bound=BOUND):
    rules, construction = compiled_rules(bound)
    programs = controllers(bound)
    cycles, seen = [], set()
    for residues, program in programs.items():
        if residues in seen:
            continue
        cycle = program.phases[:program.residue_period]
        seen.update(cycle)
        cycles.append(dict(residues=cycle, controller_returns=len(program.phases),
                           shift=program.shift))
    return dict(construction=construction, residue_cycles=cycles,
                drift_residues=sum(any(program.shift) for program in programs.values()),
                periodic_residues=sum(not any(program.shift) for program in programs.values()),
                maximum_controller_returns=max(len(program.phases) for program in programs.values()),
                maximum_guard=max(max(program.guard) for program in programs.values()),
                drift_weights_invariant=all(
                    substitute(polynomial, tuple((i, d) for i, d in enumerate(program.shift))) == polynomial
                    for program in programs.values() if any(program.shift)
                    for polynomial in program.weights.values()))


if __name__ == '__main__':
    import json
    print(json.dumps(construction_report(), indent=2))
