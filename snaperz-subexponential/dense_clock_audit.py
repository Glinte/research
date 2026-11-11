"""Audit dense-clock capacity bounds; this is not a fast period constructor."""

import hashlib
import json
from fractions import Fraction
from pathlib import Path

from coordinate_lap_certificates import explicit_cycle
from dense_clock_obstruction import (RationalClock, floor_bound, interval_bound,
                                     pullback_counts, support_frames)


def audit():
    here = Path(__file__).resolve().parent
    canonical = []
    for n in (*range(1, 13), 16):
        rows = explicit_cycle((n,)+(0,)*(n-1))
        p, H = len(rows), support_frames(n)
        masks = [tuple(value > 0 for value in row) for row in rows]
        windows = {tuple(masks[(t+k) % p] for k in range(H)) for t in range(p)}
        assert len(windows) == p
        boundaries = [Fraction(t, p) for t in range(p) if masks[t] != masks[t-1]]
        exact = pullback_counts((RationalClock(Fraction(1, p), tuple(boundaries)),), H)
        assert exact["status"] == "complete"
        interval = interval_bound(n, exact["counts"], already_pulled_back=True, candidate_period=p)
        assert interval["status"] == "not_excluded"
        times = (-p, -1, 0, p//2, p-1, p, 2*p+1)
        offsets, terms = set(), 0
        for i in range(n):
            changes = [(s, rows[s % p][i]-rows[s-1][i]) for s in range(1, p+1)
                       if rows[s % p][i] != rows[s-1][i]]
            terms += len(changes)
            offsets.update(s % p for s, _ in changes)
            for t in times:
                value = rows[0][i]+sum(delta*((t+p-s)//p) for s, delta in changes)
                assert value == rows[t % p][i]
        floors = floor_bound(n, (len(offsets),), candidate_period=p)
        assert floors["status"] == "not_excluded"
        canonical.append({"width": n, "reference_period": p,
                          "reference_sweeps": p, "reference_pair_gates": p*(n-1),
                          "support_values_read": n*p, "mask_window_entries": p*H,
                          "distinct_cyclic_support_windows": len(windows),
                          "one_clock_support_boundaries": len(boundaries),
                          "pullback": exact, "interval_filter": interval,
                          "shared_floor_slopes": 1, "shared_floor_offsets": len(offsets),
                          "floor_coordinate_change_tests": n*p,
                          "floor_nonzero_terms": terms,
                          "floor_sampled_values": len(times)*n,
                          "floor_term_evaluations": len(times)*terms,
                          "floor_filter": floors,
                          "source_constructor": "full paid canonical lap"})

    source = here/"results/binary-time-obstruction.json"
    reference = json.loads(source.read_text())["canonical_bounds"]["bounds"]
    parameter_bounds = []
    for record in reference:
        n, p = record["width"], record["reference_period"]
        one = interval_bound(n, (2,), candidate_period=p)
        two = interval_bound(n, (2, 2), candidate_period=p)
        H = support_frames(n)
        # If p>H, a single interval-decoded clock cannot have zero boundaries.
        minimum_endpoints = 0 if p <= H else (p-H+1+2*H-1)//(2*H)
        parameter_bounds.append({"width": n, "reused_period": p,
                                 "new_physical_sweeps": 0,
                                 "single_chart_single_clock_minimum_boundaries": minimum_endpoints,
                                 "one_two_boundary_clock": one,
                                 "minimum_charts_one_two_boundary_clock":
                                     (p+one["conditional_period_upper_bound"]-1)//one["conditional_period_upper_bound"],
                                 "two_two_boundary_clocks": two})

    scaling = []
    for n in (64, 256, 1024, 4096, 65536, 1048576):
        for r in (1, 2, 4):
            interval = interval_bound(n, (2,)*r)
            floors = floor_bound(n, (n,)*r)
            scaling.append({"width": n, "shared_clocks": r,
                            "interval_bound_bits": interval["conditional_period_upper_bound"].bit_length(),
                            "floor_bound_bits": floors["conditional_period_upper_bound"].bit_length(),
                            "floor_offsets_per_slope": n,
                            "canonical_period_computed": False})

    binary = []
    for bits in (4, 8, 16, 32, 64, 128):
        n, p = 2*bits, 1 << bits
        literal_rows = 0
        if bits <= 8:
            rows = [tuple(value for j in range(bits) for value in (2-((t >> j) & 1), (t >> j) & 1))
                    for t in range(p)]
            assert len(set(rows)) == p
            for row in rows:
                mass = 0
                for j, value in enumerate(row, 1):
                    mass += value
                    assert mass >= j
                assert mass == n
            literal_rows = p
        many = interval_bound(n, (2,)*bits, candidate_period=p)
        single = interval_bound(n, (p,), candidate_period=p)
        assert many["status"] == single["status"] == "not_excluded"
        binary.append({"width": n, "state_word_period": p,
                       "Snaperz_trajectory_claimed": False,
                       "literal_rows_checked": literal_rows,
                       "literal_bit_and_prefix_checks": literal_rows*n,
                       "many_clock_filter": many, "single_clock_filter": single,
                       "single_clock_boundary_proof": "every adjacent counter state has a different support"})

    huge = RationalClock(Fraction(1, 10**100+7), (Fraction(0), Fraction(1, 2)))
    huge_pullback = pullback_counts((huge,), support_frames(64))
    assert huge_pullback["counts"] == [248]
    huge_filter = interval_bound(64, huge_pullback["counts"], already_pulled_back=True,
                                 candidate_period=1 << 64)
    assert huge_filter["status"] == "excluded"
    names = ("dense_clock_obstruction.py", "dense_clock_audit.py", "test_dense_clock_obstruction.py",
             "support-history.md", "coordinate_lap_certificates.py", "snaperz.py")
    return {"scope": "Conditional single-lap capacity bounds for interval clocks and shared affine floors",
            "canonical_positive_controls": canonical,
            "reused_reference_period_source": str(source.relative_to(here)),
            "reused_reference_period_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
            "reference_parameter_bounds": parameter_bounds,
            "conditional_scaling": scaling, "binary_counter_scope_controls": binary,
            "huge_rational_clock": {"denominator": huge.speed.denominator,
                                     "pullback": huge_pullback, "filter": huge_filter,
                                     "candidate_period_is_hypothetical": True},
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "Every canonical source construction in this audit enumerates a full lap",
                "Capacity survival is not trajectory verification or a period discovery",
                "The real-speed and all-width conclusions follow from proofs, not finite sampling",
                "Binary counter words are Catalan but not claimed to follow Snaperz sweeps",
                "Native bit extraction can hide exponentially many interval boundaries",
                "Neither exponential canonical periods nor a general counting lower bound are established",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
