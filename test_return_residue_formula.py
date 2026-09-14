from copy import deepcopy
import json
from pathlib import Path
from random import Random

import pytest

from affine_return_acceleration import accelerated_count
from return_residue_formula import certificate, certify, evaluate
from snaperz import sweep
from verify_return_certificate import has_integer_solution, verify


@pytest.fixture(scope="module")
def formula():
    return certify(12, 10**12)


def test_infinite_family_and_independent_certificate(formula):
    assert formula["status"] == "certified"
    assert (formula["modulus"], formula["residue"]) == (518, 260)
    assert (formula["quotient_min"], formula["quotient_max"]) == (0, None)
    assert formula["period_coefficients"] == [27810, 214416, 211344]
    assert formula["refinements"] == 2
    assert verify(certificate(formula))["verified"]
    saved = json.loads(Path("results/weighted-width12-certificate.json").read_text())
    assert verify(saved)["midpoint_verified"]
    without_midpoint = {k: v for k, v in saved.items() if k != "midpoint"}
    assert without_midpoint == certificate(formula)


@pytest.mark.parametrize("q", [0, 1, 2])
def test_formula_against_literal_first_root_return(formula, q):
    mass = 518 * q + 260
    result = evaluate(formula, mass)
    root = (mass,) + (0,) * 11
    current, midpoint, period = root, None, 0
    while True:
        current = sweep(current)
        period += 1
        if period == result["period"] // 2:
            midpoint = current
        if current == root:
            break
        assert period <= result["period"]
    assert period == result["period"]
    assert midpoint == result["midpoint"] == (1, 1, 1, mass - 9, 0, 0, 0, 0, 0, 0, 3, 3)


@pytest.mark.parametrize("q", [5, 100, 10**6, 10**30])
def test_formula_against_numeric_guarded_acceleration(formula, q):
    mass = 518 * q + 260
    expected = accelerated_count(12, mass, max_explicit=1000, max_cycle=256)
    assert expected["status"] == "exact"
    result = evaluate(formula, mass)
    assert result["period"] == expected["period"]
    assert result["midpoint"] == expected["midpoint"]
    assert "pulses" not in result


def test_residue_and_bounded_chamber_restrictions(formula):
    for mass in (12, 259, 261, 260 - 518):
        with pytest.raises(ValueError, match="outside"):
            evaluate(formula, mass)
    singleton = certify(12, 128)
    assert singleton["quotient_min"] == singleton["quotient_max"] == 128
    assert verify(certificate(singleton))["verified"]
    assert evaluate(singleton, 128)["period"] == 16120
    for mass in (127, 129):
        with pytest.raises(ValueError, match="outside"):
            evaluate(singleton, mass)


@pytest.mark.parametrize("width,mass", [(6, 1000), (12, 256), (12, 1000),
                                       (12, 51800002), (12, 51800007),
                                       (12, 51800013), (12, 51800014)])
def test_independent_checker_on_other_chambers(width, mass):
    result = certify(width, mass, max_explicit=5000)
    assert result["status"] == "certified"
    assert verify(certificate(result))["verified"]


def test_limit_is_not_a_formula():
    result = certify(35, 35, max_explicit=10)
    assert result["status"] == "discovery_limit"
    assert "period_coefficients" not in result
    with pytest.raises(ValueError):
        evaluate(result, 35)
    with pytest.raises(ValueError):
        certificate(result)


@pytest.mark.parametrize("width,mass,refinements", [(2, 10, 30), (12, 11, 30), (12, 260, -1)])
def test_invalid_certification_parameters(width, mass, refinements):
    with pytest.raises(ValueError):
        certify(width, mass, max_refinements=refinements)


@pytest.mark.parametrize("mutation", ["period", "weight", "prefix", "repetitions", "double_lap", "midpoint"])
def test_checker_rejects_corrupted_certificates(formula, mutation):
    data = deepcopy(certificate(formula))
    repeated = next(b for b in data["blocks"] if b["kind"] == "repeat")
    if mutation == "period":
        data["period_coefficients"][0] += 1
    elif mutation == "weight":
        repeated["weight"][1] += 1
    elif mutation == "prefix":
        repeated["prefixes"][1][2][1] += 1
    elif mutation == "repetitions":
        repeated["repetitions"][1] += 1
    elif mutation == "double_lap":
        data["blocks"] *= 2
        data["period_coefficients"] = [2 * c for c in data["period_coefficients"]]
    else:
        data["midpoint"] = {"block_index": 240, "offset": 2,
                            "state": [[0, 0]] * 12}
    with pytest.raises(ValueError):
        verify(data)


def test_integer_root_solver_against_exhaustive_finite_domains():
    rng = Random(918273)
    for _ in range(4000):
        low, high = rng.randrange(4), rng.randrange(4, 12)
        j_low = (rng.randrange(-2, 3), rng.randrange(-3, 4))
        j_high = (rng.randrange(-2, 3), rng.randrange(-3, 4))
        equations = [tuple(rng.randrange(-4, 5) for _ in range(3))
                     for _ in range(rng.randrange(5))]
        expected = any(all(a * q + b * j + c == 0 for a, b, c in equations)
                       for q in range(low, high + 1)
                       for j in range(j_low[0] * q + j_low[1],
                                      j_high[0] * q + j_high[1] + 1))
        assert has_integer_solution(equations, low, high, j_low, j_high) == expected


@pytest.mark.parametrize("equations,expected", [
    ([], True), ([(0, 0, 1)], False),
    ([(2, -2, 1)], False), ([(2, -1, 0)], True),
    ([(3, -1, 0)], False), ([(1, 0, -10**30), (0, 1, -1)], True),
    ([(1, 0, -10**30), (0, 1, 1)], False),
    ([(1, -1, 0), (2, -2, 1)], False),
])
def test_integer_root_solver_on_unbounded_domains(equations, expected):
    assert has_integer_solution(equations, 1, None, (0, 1), (2, 0)) == expected
