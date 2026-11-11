"""Audit exact boundary rank against compact nonlinear compatibility."""

import json
from math import isqrt

from fibre_compatibility import (bits, minimum_degree, monomial_count,
                                 partial_compatibility_count, physical_controls,
                                 product_compatibility, rank_certificate)
from fibre_readout import PackedFibre


def degree_row(length, features):
    degree = minimum_degree(length, features)
    below, at = monomial_count(features, degree - 1), monomial_count(features, degree)
    assert below < 1 << length <= at
    return {"bits": length, "completion_features": features,
            "minimum_degree_allowed_by_rank": degree,
            "monomials_one_degree_below": below, "monomials_at_bound": at,
            "meaning": "necessary capacity only, not a decoder constructor"}


def packed_sample(length):
    word = tuple(int(i % 5 in (0, 2)) for i in range(length))
    witness = PackedFibre.from_bits(length + 2, length, word)
    actual, work = physical_controls(witness.physical_at(0), length + 2, length)
    assert actual == word
    equal = product_compatibility(actual, word)
    changed = word[:-1] + (1 - word[-1],)
    unequal = product_compatibility(actual, changed)
    assert equal == 1 and unequal == 0
    queries = [(i, word[i]) for i in range(0, length, 3)]
    count = partial_compatibility_count(length, queries)
    assert count == 1 << (length - len(queries))
    return {"bits": length, "physical_width": witness.width,
            "separated_rank": 1 << length,
            "product_factors_per_query": length,
            "equal_query": equal, "unequal_query": unequal,
            "partial_query_distinct_bits": len(queries),
            "partial_query_matching_completions": count,
            "profile_catalogue_enumerated": False, "work": work}


def finite_field_example(length, prime):
    # These are small, supplied primes. Validate them exactly rather than
    # treating an unproved prime search as a uniform construction algorithm.
    assert prime >= 2 and all(prime % d for d in range(2, isqrt(prime) + 1))
    size = 1 << length
    assert size <= prime
    for left in range(size):
        for right in range(size):
            answer = (1 - pow((left - right) % prime, prime - 1, prime)) % prime
            assert answer == int(left == right)
    return {"bits": length, "supplied_verified_prime": prime,
            "completion_features": 1, "polynomial_degree": prime - 1,
            "minimum_degree_allowed_by_rank": size - 1,
            "matrix_entries_checked": size * size,
            "modular_power_multiplications_at_most": 2 * (prime - 1).bit_length(),
            "linear_rank_still": size}


def audit():
    certificates = [rank_certificate(length + 2, length) for length in range(1, 10)]
    certificates += [rank_certificate(12, 4), rank_certificate(6, 12)]
    samples = [packed_sample(length) for length in (30, 126, 510, 1022)]
    degrees = [degree_row(length, features)
               for length in (8, 32, 128, 1022)
               for features in (1, length, length * length)]
    fields = [finite_field_example(length, prime) for length, prime in ((4, 17), (8, 257))]
    work = {key: sum(row["work"][key] for row in certificates + samples)
            for key in samples[0]["work"]}
    return {
        "scope": "exact uniform fibre/history compatibility, not the canonical pulse-count query",
        "identity_minor_certificates": certificates,
        "compact_product_samples": samples,
        "polynomial_degree_capacity_bounds": degrees,
        "one_feature_high_degree_escape": fields,
        "work": {**work,
                 "complete_physical_laps_enumerated": 0,
                 "large_compatibility_matrices_materialized": 0,
                 "finite_field_entries_checked": sum(row["matrix_entries_checked"] for row in fields)},
    }


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
