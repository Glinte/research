"""Compare a function of nested repetitions with a sum of arbitrary grammars."""

from carry_return_linear import first_nonzero
from level_history import Check
from rank_power_words import Locations, check_terms, parse
from rank_product_sum import equal_target


def _window(terms, start, k):
    """Translate a reading. The common interval constraint clips both ends."""
    return tuple(
        (letter, Locations(loc.start - start, loc.axes))
        for letter, loc in terms
        if loc.start < start + k and loc.last() >= start
    )


def _residual(expansions, function, k, shifts):
    """Test a determinant identity on one block, including translated margins."""
    coefficients = {}
    for c, start in shifts:
        coefficients[start] = coefficients.get(start, 0) + c
    weights = []
    readings = [((None, Locations(0).repeat(1, k)),)]
    for start, weight in coefficients.items():
        if weight:
            weights.append(weight)
            readings.extend(_window(terms, start, k) for terms in expansions)
    if not weights:
        return True
    r = len(expansions)

    def zero(_, *letters):
        return not sum(
            c * function(*letters[i*r:(i+1)*r]) for i, c in enumerate(weights)
        )

    return check_terms(readings, zero)


def power_sum(w, operands, function, streams, depth, width):
    """Test function(*operands) == sum(streams) pointwise or return None.

    Only the operands must parse. Both lists have fixed positive arity.
    """
    operands, streams = tuple(operands), tuple(streams)
    if not operands or not streams:
        raise ValueError("use at least one operand and one summand")
    n = w.size[operands[0]]
    if any(w.size[x] != n for x in (*operands, *streams)):
        return False
    if not n:
        return True

    def at(u):
        return function(*(w.at(x, u) for x in operands))

    for i in (0, n-1):
        if at(i) != sum(w.at(x, i) for x in streams):
            return False

    expansions = []
    for x in operands:
        terms = parse(w, x, depth, width)
        if terms is None:
            return None
        expansions.append(terms)

    # Disjoint pulses often give a constant product even if the summands
    # vary. One tuple test then avoids all shifted box intersections.
    value = at(0)
    if check_terms(expansions, lambda *xs: function(*xs) == value):
        if value:
            offset = Check(w).image(operands[0], lambda _: -value)
            streams = (*streams, offset)
        return first_nonzero(w, streams) == n

    def residual(k, shifts):
        return _residual(expansions, function, k, shifts)

    return equal_target(w, streams, at, residual)
