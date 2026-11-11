"""Exact finite audits for sparse rational trajectory charts.

The representation lower bound is proved in sparse-trajectory-obstruction.md.
These routines check finite certificates; they are not a period accelerator.
"""

from dataclasses import dataclass
from fractions import Fraction


def normalize(terms):
    coefficients = {}
    for exponent, coefficient in terms:
        if type(exponent) is not int or exponent < 0:
            raise ValueError("the finite checker uses nonnegative integer powers")
        coefficients[exponent] = coefficients.get(exponent, 0) + Fraction(coefficient)
    return tuple(sorted((e, c) for e, c in coefficients.items() if c))


def polynomial_value(terms, parameter):
    parameter = Fraction(parameter)
    return sum((c * parameter ** e for e, c in terms), Fraction(0))


@dataclass(frozen=True)
class RationalCoordinate:
    numerator: tuple
    denominator: tuple = ((0, 1),)

    def __post_init__(self):
        object.__setattr__(self, "numerator", normalize(self.numerator))
        object.__setattr__(self, "denominator", normalize(self.denominator))
        if not self.denominator:
            raise ValueError("the denominator cannot be identically zero")

    def constant_value(self):
        """Return the exact constant, or None for a nonconstant function."""
        numerator, denominator = dict(self.numerator), dict(self.denominator)
        exponent = next(iter(denominator))
        candidate = numerator.get(exponent, 0) / denominator[exponent]
        if all(numerator.get(e, 0) == candidate * denominator.get(e, 0)
               for e in numerator.keys() | denominator.keys()):
            return candidate
        return None

    def support_charge(self):
        if self.constant_value() is not None:
            return None
        return len(dict(self.numerator).keys() | dict(self.denominator).keys()) - 1

    def value(self, parameter):
        divisor = polynomial_value(self.denominator, parameter)
        if divisor == 0:
            raise ValueError("sampled parameter is a pole of the displayed formula")
        return polynomial_value(self.numerator, parameter) / divisor


def chart_bound(coordinates, mass, parameter_domain="positive"):
    """Capacity bound; zero/negative parameters require the larger model."""
    if type(mass) is not int or mass < 0 or not coordinates:
        raise ValueError("a nonnegative mass and a nonempty vector are required")
    if parameter_domain not in ("positive", "nonnegative", "real"):
        raise ValueError("unknown parameter domain")
    charges = [f.support_charge() for f in coordinates]
    choices = [(charge, i) for i, charge in enumerate(charges) if charge is not None]
    if not choices:
        return {"charge": 1, "capacity": 1, "witness_coordinate": None}
    charge, witness = min(choices)
    capacity = (mass + 1) * charge
    if parameter_domain == "nonnegative":
        capacity += 1
    elif parameter_domain == "real":
        capacity = 2 * capacity + 1
    return {"charge": charge, "capacity": capacity, "witness_coordinate": witness}


def check_chart(coordinates, parameters, expected_states, mass,
                parameter_domain="positive"):
    """Check all supplied samples exactly, including distinctness and poles.

    This checks the supplied finite domain only, not unlisted points, a
    transition law, canonical membership, or an infinite family identity.
    """
    bounds = chart_bound(coordinates, mass, parameter_domain)
    parameters = tuple(map(Fraction, parameters))
    expected_states = tuple(tuple(s) for s in expected_states)
    if len(parameters) != len(expected_states) or not parameters:
        raise ValueError("nonempty aligned parameters and states are required")
    if len(set(parameters)) != len(parameters):
        raise ValueError("chart parameters must be distinct")
    if parameter_domain == "positive" and any(t <= 0 for t in parameters):
        raise ValueError("positive parameters required")
    if parameter_domain == "nonnegative" and any(t < 0 for t in parameters):
        raise ValueError("nonnegative parameters required")
    if len(set(expected_states)) != len(expected_states):
        raise ValueError("a primitive-lap chart must represent distinct states")
    for parameter, expected in zip(parameters, expected_states):
        values = tuple(f.value(parameter) for f in coordinates)
        if any(v.denominator != 1 or v < 0 for v in values) or sum(values) != mass:
            raise ValueError("formula does not give a nonnegative integer mass-M state")
        if values != expected:
            raise ValueError("formula and supplied state disagree")
    if len(parameters) > bounds["capacity"]:
        raise AssertionError("valid samples violated the proved chart capacity")
    return dict(bounds, samples=len(parameters))


def interpolate(values):
    """Literal Lagrange interpolation at 1,...,len(values); charged discovery.

    This exists only to construct small audit examples from enumerated data.
    It is not a cheap constructor for a previously unknown trajectory.
    """
    result = {}
    for j, value in enumerate(values, 1):
        basis = {0: Fraction(value)}
        for k in range(1, len(values) + 1):
            if k == j:
                continue
            product = {}
            for e, c in basis.items():
                product[e] = product.get(e, 0) - k * c / (j - k)
                product[e + 1] = product.get(e + 1, 0) + c / (j - k)
            basis = product
        for e, c in basis.items():
            result[e] = result.get(e, 0) + c
    return RationalCoordinate(tuple(result.items()))


def interpolate_chart(states):
    if not states or any(len(s) != len(states[0]) for s in states):
        raise ValueError("a nonempty rectangular state list is required")
    return tuple(interpolate(values) for values in zip(*states))
