"""Full-lap diagnostic; all discovery is explicitly charged."""

import json

from modular_clock_audit import head_lap
from reset_clock_sums import (
    factor, head_from_clocks, positive_support_bound, reset_word, signed_bounds,
    signed_prime_power_optimum, sparse_twice_prime_optimum,
)


def audit_width(width):
    heads = head_lap(width)
    word = reset_word(heads)
    period = len(word)
    factors = factor(period)
    assert min(word) >= 0 and sum(word) == period and word.count(width) == 1
    positive = positive_support_bound(word)
    signed = signed_bounds(word)
    optimum = (signed_prime_power_optimum(word) if len(factors) <= 1
               else sparse_twice_prime_optimum(word))
    exact = None
    if optimum is not None:
        clocks = optimum["clocks"]
        assert max(r["clock_count_lower_bound"] for r in signed) <= len(clocks)
        queries = (0, 1, period - 1, period, period + 1, period // 2, 10 ** 40 + 123)
        for time in queries:
            assert head_from_clocks(width, time, clocks) == heads[time % period]
        exact = {key: value for key, value in optimum.items() if key != "clocks"}
        exact["negative_coefficients"] = sum(c < 0 for _, _, c in clocks)
        exact["head_random_access_checks"] = len(queries)
    return {"width": width, "period": period, "factorization": factors,
            "literal_discovery_sweeps": period, "supplied_word_length": period,
            "reset_events": sum(v != 0 for v in word),
            "nonnegative": positive, "signed_lower_bound_certificates": signed,
            "exact_signed_optimum": exact}


if __name__ == "__main__":
    print(json.dumps({"scope": "optimization of already enumerated reset words; not a pulse counter",
                      "records": [audit_width(n) for n in list(range(3, 31)) + [31, 35, 50]]}, indent=2))
