"""Reproduce finite checks for the sparse-trajectory representation bound."""

from fractions import Fraction
from itertools import product
import json

from scalar_counter import streaming_count
from snaperz import sweep
from sparse_trajectory import (
    RationalCoordinate, check_chart, interpolate_chart, normalize,
)


def scalar_audit():
    numerators = [normalize(enumerate(c)) for c in product((-1, 0, 1), repeat=4)]
    denominators = [normalize(enumerate(c)) for c in product((-1, 0, 1), repeat=3)
                    if any(c)]
    parameters = [Fraction(j, 2) for j in range(1, 25)]
    formulas = constants = evaluations = poles = integer_hits = 0
    for numerator in numerators:
        for denominator in denominators:
            function = RationalCoordinate(numerator, denominator)
            formulas += 1
            charge = function.support_charge()
            if charge is None:
                constants += 1
                continue
            hits = [0] * 5
            for parameter in parameters:
                try:
                    value = function.value(parameter)
                except ValueError:
                    poles += 1
                    continue
                evaluations += 1
                if value.denominator == 1 and 0 <= value <= 4:
                    hits[int(value)] += 1
                    integer_hits += 1
            assert max(hits) <= charge
            assert sum(hits) <= 5 * charge
    return {"formulas": formulas, "constant_formulas": constants,
            "nonpole_evaluations": evaluations, "excluded_poles": poles,
            "integer_hits_in_0_through_4": integer_hits,
            "scope": "finite exact checks of the scalar root-bound consequence"}


def complete_orbit(width):
    root = (width,) + (0,) * (width - 1)
    state, orbit = root, []
    while True:
        orbit.append(state)
        state = sweep(state)
        if state == root:
            return orbit


def chart_cover_audit():
    records = []
    for width in range(1, 15):
        orbit = complete_orbit(width)
        for kind in ("consecutive_windows", "three_residue_classes"):
            groups = ([orbit[j:j + 6] for j in range(0, len(orbit), 6)]
                      if kind == "consecutive_windows"
                      else [orbit[j::3] for j in range(min(3, len(orbit)))])
            # Bound interpolation work explicitly; split long residue lists.
            groups = [group[j:j + 6] for group in groups for j in range(0, len(group), 6)]
            covered, charge, terms = set(), 0, 0
            for group in groups:
                coordinates = interpolate_chart(group)
                checked = check_chart(coordinates, range(1, len(group) + 1), group, width)
                covered.update(group)
                charge += checked["charge"]
                terms += sum(len(f.numerator) + len(f.denominator) for f in coordinates)
            assert covered == set(orbit)
            assert len(orbit) <= (width + 1) * charge
            records.append({"width": width, "period": len(orbit), "partition": kind,
                            "charts": len(groups), "charge": charge,
                            "stored_terms": terms,
                            "explicit_discovery_states": len(orbit)})
    return records


def modulo_escape_audit():
    """A scope check: modular formulas compactly list many Catalan states.

    These states are NOT claimed to be successive Snaperz orbit states.
    """
    records = []
    for pairs in range(1, 13):
        states = set()
        for time in range(2 ** pairs):
            state = tuple(value for i in range(pairs)
                          for value in (1 + ((time >> i) & 1), 1 - ((time >> i) & 1)))
            prefix = 0
            for i, value in enumerate(state, 1):
                prefix += value
                assert prefix >= i
            assert prefix == 2 * pairs
            states.add(state)
        assert len(states) == 2 ** pairs
        records.append({"width_and_mass": 2 * pairs, "distinct_states": len(states)})
    return {"scope": "floor/mod escape, not a Snaperz trajectory or counter",
            "records": records}


def main():
    canonical = []
    for width in (24, 31, 50):
        result = streaming_count(width)
        assert result["status"] == "verified"
        period = result["period"]
        reduced = width - 16
        divisor = (reduced + 466) * (reduced + 1)
        canonical.append({
            "physical_width": width,
            "verified_period": period,
            "physical_chart_charge_lower_bound": (period + width) // (width + 1),
            "sixteen_cell_section_charge_lower_bound": (period + divisor - 1) // divisor,
            "literal_sweep_evaluations": result["sweep_evaluations"],
        })
    print(json.dumps({
        "scope": "audit of a representation lower bound, not an accelerated counter",
        "scalar": scalar_audit(),
        "canonical_chart_covers": chart_cover_audit(),
        "verified_period_examples": canonical,
        "modular_scope_counterexample": modulo_escape_audit(),
    }, indent=2))


if __name__ == "__main__":
    main()
