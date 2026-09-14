import pytest

from affine_return_acceleration import accelerated_count
from near_mass_audit import chamber_summary, literal_check, multiple_candidate_count


@pytest.mark.parametrize("width", [3, 6, 12, 15, 17, 24, 31, 33])
@pytest.mark.parametrize("offset", [0, 1, 2, 4, 8])
def test_older_motifs_preserve_exact_results_and_limits(width, offset):
    mass = width + offset
    expected = accelerated_count(width, mass, max_explicit=10000, max_cycle=256)
    actual = multiple_candidate_count(width, mass, max_explicit=10000)
    assert actual["status"] == expected["status"]
    if actual["status"] == "exact":
        assert actual["period"] == expected["period"]
        assert actual["midpoint"] == expected["midpoint"]
        assert literal_check(actual)["period_and_midpoint_agree"]
    else:
        assert "period" not in actual
    assert ("pulses" in actual) == (mass == width and actual["status"] == "exact")


@pytest.mark.parametrize("mass", [1000, 10**12])
def test_older_candidates_find_useful_large_mass_loops(mass):
    expected = accelerated_count(12, mass, max_explicit=1000, max_cycle=256)
    actual = multiple_candidate_count(12, mass, max_explicit=1000)
    assert actual["status"] == "exact"
    assert actual["period"] == expected["period"]
    assert actual["midpoint"] == expected["midpoint"]
    assert actual["statistics"]["older_candidates"] > 0
    assert actual["statistics"]["explicit_returns"] < expected["statistics"]["explicit_returns"]


def test_exhausted_candidate_budget_still_executes_exact_returns():
    expected = accelerated_count(12, 1000, max_explicit=10000)
    actual = multiple_candidate_count(12, 1000, max_candidates=1, max_explicit=10000)
    assert actual["statistics"]["candidate_budget_exhausted"]
    assert actual["statistics"]["candidates"] == 1
    assert actual["period"] == expected["period"]
    assert actual["midpoint"] == expected["midpoint"]


def test_chamber_summary_distinguishes_singletons_and_unbounded_domains():
    singleton = chamber_summary(12, 12, 100)
    assert singleton["chamber_kind"] == "singleton"
    assert singleton["minimum_mass"] == singleton["maximum_mass"] == 12
    uniform = chamber_summary(17, 17, 1000)
    assert uniform["chamber_kind"] == "unbounded"
    assert uniform["minimum_mass"] == 17 and uniform["maximum_mass"] is None
    assert uniform["period_coefficients"] == [450, 1, 0]


def test_explicit_budget_never_produces_a_guessed_period():
    result = multiple_candidate_count(35, max_explicit=3)
    assert result["status"] == "return_limit"
    assert "period" not in result
    assert result["statistics"]["explicit_returns"] == 3


@pytest.mark.parametrize("kwargs", [{"max_explicit": 0}, {"max_cycle": 0},
                                     {"max_candidates": 0}, {"candidates_per_key": 0}])
def test_positive_budgets_required(kwargs):
    with pytest.raises(ValueError):
        multiple_candidate_count(12, **kwargs)
