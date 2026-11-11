"""Necessary bounds for canonical laps described by shared phase clocks.

These functions do not discover a period or certify a trajectory. The
all-width proofs, including the shared-floor extension, are in
dense-clock-obstruction.md. Arithmetic is exact; no common period is scanned.
"""

from dataclasses import dataclass
from fractions import Fraction
from math import comb, prod


def _integer(value, name, minimum=0):
    if type(value) is not int or value < minimum:
        raise ValueError(f"{name} must be an integer >= {minimum}")
    return value


def _rational(value):
    if type(value) is not int and not isinstance(value, Fraction):
        raise ValueError("exact int or Fraction required")
    return Fraction(value)


def support_frames(width):
    _integer(width, "width", 1)
    return 1 if width <= 2 else 2*width-4


def hyperplane_face_bound(number, dimension):
    """Upper bound on all sign patterns, including zero-dimensional faces."""
    _integer(number, "number")
    _integer(dimension, "dimension")
    return sum((1 << j)*comb(number, j) for j in range(min(number, dimension)+1))


def _counts(values):
    return tuple(_integer(value, "boundary count") for value in values)


def _result(width, pieces, counts, capacity, kind, candidate_period):
    H = support_frames(width)
    _integer(pieces, "pieces", 1)
    bound = pieces*(H-1+capacity)
    result = {"status": "bound_only", "kind": kind, "width": width,
              "pieces": pieces, "support_frames": H, "counts": list(counts),
              "nonconstant_clocks": sum(value > 0 for value in counts),
              "mask_window_capacity_per_chart": capacity,
              "conditional_period_upper_bound": bound,
              "orbit_sweeps": 0}
    if candidate_period is not None:
        _integer(candidate_period, "candidate_period", 1)
        result.update(candidate_period=candidate_period,
                      status="excluded" if candidate_period > bound else "not_excluded")
    return result


def interval_bound(width, endpoint_counts, *, pieces=1,
                   already_pulled_back=False, candidate_period=None):
    """Use endpoint counts, or exact H-frame pullback counts when supplied.

    Passing the necessary bound means only 'not_excluded', never 'verified'.
    All charts must satisfy the supplied count bounds. For heterogeneous
    charts, add their one-piece conditional bounds externally.
    """
    H = support_frames(width)
    counts = _counts(endpoint_counts)
    if type(already_pulled_back) is not bool:
        raise ValueError("already_pulled_back must be bool")
    multiplier = 1 if already_pulled_back else H
    capacity = prod(max(1, 2*multiplier*count) for count in counts)
    result = _result(width, pieces, counts, capacity, "interval_decoding", candidate_period)
    result["counts_are_pulled_back"] = already_pulled_back
    return result


def floor_bound(width, offset_counts, *, pieces=1, candidate_period=None):
    """Bound affine coordinate formulas using shared slopes and floor offsets."""
    H = support_frames(width)
    counts = _counts(offset_counts)
    clocks = sum(value > 0 for value in counts)
    phase_strata = prod(max(1, 2*H*count) for count in counts)
    faces = hyperplane_face_bound(width*H, clocks+1)
    result = _result(width, pieces, counts, phase_strata*faces,
                     "shared_affine_floors", candidate_period)
    result.update(phase_strata_bound=phase_strata,
                  affine_sign_patterns_bound=faces,
                  affine_dimension=clocks+1)
    return result


@dataclass(frozen=True)
class RationalClock:
    speed: Fraction
    boundaries: tuple

    def __post_init__(self):
        object.__setattr__(self, "speed", _rational(self.speed) % 1)
        object.__setattr__(self, "boundaries",
                           tuple(sorted({_rational(point) % 1 for point in self.boundaries})))


def pullback_counts(clocks, frames, *, max_translations=1000000):
    """Exact boundary union, with a budget charged before allocating sets.

    Count {boundary - k*speed mod 1 : 0 <= k < frames}. The bound does not
    require rational speeds, but this optional computational sharpening does.
    """
    clocks = tuple(clocks)
    _integer(frames, "frames", 1)
    _integer(max_translations, "max_translations")
    if any(not isinstance(clock, RationalClock) for clock in clocks):
        raise ValueError("RationalClock instances required")
    work = frames*sum(len(clock.boundaries) for clock in clocks)
    if work > max_translations:
        return {"status": "inconclusive", "required_boundary_translations": work,
                "boundary_translations": 0, "orbit_sweeps": 0}
    counts = []
    for clock in clocks:
        points = {(boundary-k*clock.speed) % 1
                  for boundary in clock.boundaries for k in range(frames)}
        counts.append(len(points))
    return {"status": "complete", "counts": counts,
            "boundary_translations": work, "orbit_sweeps": 0}
