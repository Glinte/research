"""Reproducible closure certificates, next-step failures, and full cost audit."""

import json
from time import perf_counter

from arithmetic_flux_benchmark import literal_verify
from arithmetic_return_family import Family, canonical_count, section_return
from return_family_certificate import certify, discover
from return_family_table import table_count


def emit(record):
    print(json.dumps(record, sort_keys=True), flush=True)


def main():
    cases = [(3, 1, 1), (5, 0, 1), (5, 0, 5), (15, 15, 8), (5, 0, 13)]
    for d, q, removed in cases:
        started = perf_counter()
        candidate = discover(d, q, removed)
        assert candidate["status"] == "candidate"
        result = certify(d, q, removed, candidate["intermediate_heads"])
        result.update({"kind": "all_suffix_certificate", "seconds": perf_counter() - started})
        emit(result)
    for removed in range(1, 65):
        started = perf_counter()
        result = discover(31, 435, removed, max_interval_gates=500000)
        result.update({"kind": "next_zero_prefix_search", "seconds": perf_counter() - started})
        emit(result)
    for removed, state in ((1, (1, 1, 1)), (1, (1, 2, 0)),
                           (1, (2, 0, 1)), (2, (1, 1, 1)), (3, (1, 1))):
        result = section_return(Family(31, 435), state, removed)
        result["kind"] = "next_family_counterexample"
        emit(result)
    for width in (31, 35, 50):
        for removed in (3, 8, 16):
            started = perf_counter()
            result = canonical_count(width, removed)
            result.update({"kind": "canonical_full_count", "seconds": perf_counter() - started})
            result["verification"] = literal_verify(width, result)
            work = result["period_statistics"]
            assert sum(work[k] for k in ("full_sweeps", "tail_sweeps", "injection_sweeps")) == result["period"] - 1
            emit(result)
    for dimension, d, q in [(8, 10**80 + 31, 10**100 + 435),
                             (15, 31, 435), (19, 31, 435), (34, 31, 435)]:
        started = perf_counter()
        result = table_count(dimension, d, q)
        result.update({"kind": "explicit_table_variant", "seconds": perf_counter() - started})
        emit(result)


if __name__ == "__main__":
    main()
