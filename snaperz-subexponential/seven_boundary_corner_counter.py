"""Exact corner excursions, with explicit exits at uncertified corner profiles.

The threshold-18 interval counter supplies first corner arrivals. Native
unbounded-domain certificates supply outgoing corner Q returns on demand.
At most 3*18**2 distinct corners can occur at fixed mass. A failed native
construction is a stopping condition, never a guessed return or period.
"""

from collections import Counter
from dataclasses import dataclass
from functools import lru_cache

from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_interval import FIELDS, count_until_corner, physical
from seven_boundary_outer_transfer import certificate as outer_certificate
from seven_boundary_symbolic import compile_domain
from seven_boundary_thin_transfer import certificate as thin_certificate
from seven_boundary_three_transfer import checked_lower, verify_certificate as three_certificate


BOUND = 18
MODULUS = 12
OPERATION_CAP = 2048
CORNER_BOUND = 3*BOUND**2
INDICES = (1, 3, 4)


def checked_point(values):
    if (len(values) != 3 or any(type(x) is not int or x < 0 for x in values)
            or values[0] < 1):
        raise ValueError('integer parameters b>=1,a,c>=0 required')
    return tuple(values)


def is_corner(point):
    return sum(x < BOUND for x in point) >= 2


def profile(point, *, modulus=MODULUS):
    point = checked_point(point)
    if type(modulus) is not int or modulus not in (12, 36):
        raise ValueError('certified corner profile modulus must be 12 or 36')
    if not is_corner(point):
        raise ValueError('a threshold-18 corner is required')
    # The sole large coordinate is replaced by its unbounded residue ray.
    return tuple((BOUND, None, x % modulus) if x >= BOUND else (x, x, None) for x in point)


@lru_cache(maxsize=None, typed=True)
def transfer_certificates(three_lower=12, extra_transfers=False):
    checked_lower(three_lower)
    if type(extra_transfers) is not bool:
        raise ValueError('extra_transfers must be boolean')
    verify_drifts()
    three_certificate(c_lower=three_lower)
    outer_certificate()
    thin_certificate()
    if extra_transfers:
        from seven_boundary_corner_transfers import verify_certificates
        verify_certificates()


@dataclass(frozen=True)
class CornerCertificate:
    pieces: tuple
    work: dict
    unfinished: tuple | None = None


@lru_cache(maxsize=None, typed=True)
def compile_profile(source, three_lower=12, extra_transfers=False):
    transfer_certificates(three_lower, extra_transfers)
    initial = [(1, 1)]*6
    residues = {}
    for index, (low, high, residue) in zip(INDICES, source):
        initial[index] = low, high
        if residue is not None:
            residues[index] = residue
    if extra_transfers and initial[1] == (1, 1) and initial[3] == (0, 0):
        from seven_boundary_separated import compile_separated
        pieces, work = compile_separated(tuple(initial), residues, 36)
        return CornerCertificate(pieces, work)
    try:
        pieces, work = compile_domain(tuple(initial), residues, modulus=36 if extra_transfers else MODULUS,
                                     cap=OPERATION_CAP, use_outer=True, thin_lower=2, three_lower=three_lower,
                                     extra_transfers=extra_transfers)
    except AssertionError as error:
        detail = error.args[0] if len(error.args) == 1 else None
        if not isinstance(detail, tuple) or not detail or detail[0] != 'unclassified residue domain':
            raise
        # Discard every partial branch. Only a complete domain certificate
        # may be used for an outgoing return.
        return CornerCertificate((), {}, detail)
    if not pieces:
        raise AssertionError('empty corner source profile')
    return CornerCertificate(pieces, work)


def corner_return(point, work=None, *, three_lower=12, extra_transfers=False):
    point = checked_point(point)
    proof = compile_profile(profile(point, modulus=36 if extra_transfers else MODULUS), three_lower, extra_transfers)
    work = Counter() if work is None else work
    work['corner_certificate_queries'] += 1
    if proof.unfinished is not None:
        work['uncertified_corner_queries'] += 1
        return None
    original = (1, point[0], 1, point[1], point[2], 1)
    matches = [piece for piece in proof.pieces
               if all(low <= x and (high is None or x <= high)
                      for x, (low, high) in zip(original, piece.box))]
    if len(matches) != 1:
        raise AssertionError('corner certificate does not select exactly one source piece')
    answer = matches[0].apply(original)
    destination = tuple(answer['endpoint'][i] for i in (2, 4, 5))
    answer['boundary_returns'] = 1
    answer['sigma_visits'] = int(min(destination) < BOUND)
    if not is_corner(destination):
        continuation = count_until_corner(*destination, work, bound=BOUND)
        if continuation['event'] != 'exit':
            raise AssertionError('a corner entered a disjoint corner-free cycle')
        answer['endpoint'] = continuation['endpoint']
        for field in FIELDS:
            answer[field] += continuation[field]
    work['corner_returns'] += 1
    return answer


def count(b, a, c, work=None, *, three_lower=12, extra_transfers=False):
    """Primitive period, or first uncertified corner (possibly at time zero).

    Every returned count is exact. An exit is not a claim about the rest
    of the orbit. Construction is included in the polynomial binary-mass
    cost; the operation cap is fixed, independent of the query's mass.
    """
    checked_lower(three_lower)
    if type(extra_transfers) is not bool:
        raise ValueError('extra_transfers must be boolean')
    source = checked_point((b, a, c))
    work = Counter() if work is None else work
    prefix = dict.fromkeys(FIELDS, 0)
    point = source
    if not is_corner(source):
        entrance = count_until_corner(*source, work, bound=BOUND)
        if entrance['event'] == 'cycle':
            return entrance
        prefix = {name: entrance[name] for name in FIELDS}
        point = tuple(entrance['endpoint'][i] for i in (2, 4, 5))
    root, seen = point, set()
    totals = dict.fromkeys(FIELDS, 0)
    while point not in seen:
        if len(seen) >= CORNER_BOUND:
            raise AssertionError('fixed-mass corner bound exceeded')
        seen.add(point)
        answer = corner_return(point, work, three_lower=three_lower, extra_transfers=extra_transfers)
        if answer is None:
            return dict(event='exit', endpoint=physical(point),
                        **{name: prefix[name]+totals[name] for name in FIELDS})
        for name in FIELDS:
            totals[name] += answer[name]
        point = tuple(answer['endpoint'][i] for i in (2, 4, 5))
    if point != root:
        raise AssertionError('injective corner returns entered a cycle away from their root')
    # The entrance is part of this same cycle. Counting a complete period
    # from its corner phase already includes it, so do not add the prefix.
    return dict(event='cycle', endpoint=physical(source), **totals)
