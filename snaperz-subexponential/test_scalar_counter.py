import pytest

from scalar_counter import streaming_count
from snaperz import reference_count


@pytest.mark.parametrize("n", range(1, 25))
def test_streaming_counter_matches_independent_orbit_reference(n):
    expected = reference_count(n)
    actual = streaming_count(n)
    assert actual["status"] == "verified"
    assert all(actual[key] == value for key, value in expected.items())
    p = expected["period"]
    assert actual["sweep_evaluations"] == p + (p // 2 if p % 2 == 0 else 0)


def test_scalar_timeout_never_reports_partial_counts():
    result = streaming_count(24, timeout=1e-12)
    assert result["status"] == "time_limit"
    assert "period" not in result and "pulses" not in result
