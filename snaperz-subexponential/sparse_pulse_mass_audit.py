"""Audit mass bounds, huge-clock exclusions, and the dense-predicate boundary."""

import hashlib
import json
from math import isqrt
from pathlib import Path

from coordinate_lap_certificates import explicit_cycle
from flow_grammar_obstruction import sweep_with_trace
from modular_lap_certificates import (LocalChecker, ModularLap, TimeProgram, Work,
                                      interval_word, periodic_word, verify_modular_lap)
from sparse_pulse_mass_obstruction import (one_hot_clock_profiles, one_hot_clock_row,
                                           profile_capacity_filter, uniform_piece_bound)


def overlay_lap(bits):
    n, a = 2*bits+4, 1 << bits
    b, T = a+1, a*(a+1)
    program = TimeProgram()
    cases = [(3-B, A, B, 1-A)+(1,)*(n-4) for B in (0, 1) for A in (0, 1)]
    traces = [sweep_with_trace(row)[1] for row in cases]
    prefix = [(n-t,)+(1,)*t+(0,)*(n-t-1) for t in range(n)]
    prefix_pre = [sweep_with_trace(row)[1] for row in prefix]

    def two_pulses(values):
        low = program.pulse(b, n+b-1, program.value(values[2]), program.value(values[0]))
        high = program.pulse(b, n+b-1, program.value(values[3]), program.value(values[1]))
        return program.pulse(a, n+a-1, high, low)

    def family(rows, block, size):
        return tuple(program.cut(n, interval_word(program, [row[i] for row in rows]),
                                 two_pulses([row[i] for row in block])) for i in range(size))

    coordinates = family(prefix, cases, n)
    pre = family(prefix_pre, traces, n-1)
    return ModularLap(n, n+T, program, coordinates, pre,
                      {"prefix_rows_from_formula": n, "two_pulse_case_rows": 4,
                       "explicit_gate_operations": (n+4)*(n-1),
                       "compiled_source_values": (n+4)*(2*n-1),
                       "canonical_lap_enumerated": False})


def audit():
    huge_clocks = []
    for bits in (4, 8, 16, 32, 64, 128):
        candidate = overlay_lap(bits)
        n = candidate.width
        checker = LocalChecker(tuple(candidate.program.nodes), Work(5000000), 65536, 100000)
        checker.require_distinct_times(candidate.coordinates, candidate.horizon)
        profiles = tuple(checker.active_pulses(root, 0, n) for root in candidate.coordinates)
        assert sum(map(len, profiles)) == 4
        result = profile_capacity_filter(n, profiles, n, candidate.horizon)
        assert result["status"] == "excluded"
        uniform = uniform_piece_bound(n, 4, 12)
        # The profile-specific test is stronger at small parameters; the universal
        # bound eventually excludes these enormous intervals independently of m.
        global_result = verify_modular_lap(candidate)
        assert global_result["status"] == "rejected"
        huge_clocks.append({"bits": bits, "width": n, "horizon": candidate.horizon,
                            "allocated_program_nodes": len(candidate.program.nodes),
                            "construction": candidate.construction,
                            "previous_common_clock_filter": "not_excluded",
                            "common_clock_filter_work": checker.work.counts,
                            "mass_profile_filter": result, "uniform_mass_bound": uniform,
                            "full_local_checker_rejection": global_result})

    primes = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131)
    assert all(all(p % d for d in range(2, isqrt(p)+1)) for p in primes)
    positive = []
    for count in (2, 4, 8, 16, 32):
        profiles, period = one_hot_clock_profiles(primes[:count])
        n = len(profiles)
        result = profile_capacity_filter(n, profiles, 0, period)
        assert result["status"] == "not_excluded" and result["distinct_rows_upper_bound"] == period
        for time in (0, 1, period-1):
            row = one_hot_clock_row(profiles, time)
            assert sum(row) == n
            prefix_mass = 0
            for j, value in enumerate(row, 1):
                prefix_mass += value
                assert prefix_mass >= j
        positive.append({"width": n, "clock_moduli": primes[:count], "primitive_state_word_period": period,
                         "maximum_coordinate_pulses": 1, "state_word_injectivity_proof": "all clock residues are recorded",
                         "constructed_pulse_occurrences": n, "literal_rows_checked": 3,
                         "literal_prefix_additions": 3*n, "literal_pulse_evaluations": 3*n,
                         "Snaperz_trajectory_claimed": False, "filter": result})

    canonical = []
    for n in (2, 3, 4):
        rows = explicit_cycle((n,)+(0,)*(n-1))
        program = TimeProgram()
        coordinates = tuple(periodic_word(program, [row[i] for row in rows]) for i in range(n))
        checker = LocalChecker(tuple(program.nodes), Work(100000), 65536, 100000)
        profiles = tuple(checker.active_pulses(root, 0, 0) for root in coordinates)
        result = profile_capacity_filter(n, profiles, 0, len(rows))
        assert result["status"] == "not_excluded"
        canonical.append({"width": n, "period": len(rows), "reference_sweeps": len(rows),
                           "reference_gates": len(rows)*(n-1), "compiled_values": n*len(rows), "filter": result})

    scaling = []
    for n in (64, 256, 1024, 4096, 65536, 1048576):
        for k in (1, 4, 16):
            K = n*k
            threshold = isqrt(K*(2+n//k).bit_length())+1
            result = uniform_piece_bound(n, K, threshold)
            assert result["status"] == "complete"
            bound = result["injective_interval_length_upper_bound"]
            encoded = bound.to_bytes((bound.bit_length()+7)//8, "big")
            scaling.append({"width": n, "coordinate_pulses_max": k, "total_coordinate_pulses_bound": K,
                            "threshold": threshold, "radius": result["radius"],
                            "conditional_interval_bound_bits": result["bound_bits"],
                            "small_clock_bits": result["universal_small_clock_period"].bit_length(),
                            "mass_ball_bits": result["mass_ball_capacity"].bit_length(),
                            "bound_sha256": hashlib.sha256(encoded).hexdigest(), "work": result["work"],
                            "canonical_period_computed": False})

    dense = []
    for bits in (4, 8, 16, 32, 64, 128):
        if bits <= 8:
            rows = [tuple(value for j in range(bits) for value in (2-((t >> j) & 1), (t >> j) & 1))
                    for t in range(1 << bits)]
            assert len(set(rows)) == 1 << bits and all(sum(row) == 2*bits for row in rows)
        dense.append({"width": 2*bits, "state_word_period": 1 << bits,
                      "dense_modular_interval_tests_per_coordinate": 1,
                      "equivalent_single_residue_occurrences": 2*((1 << bits)-1),
                      "Snaperz_trajectory_claimed": False,
                      "literal_rows_checked": (1 << bits) if bits <= 8 else 0})
    here = Path(__file__).resolve().parent
    names = ("sparse_pulse_mass_obstruction.py", "sparse_pulse_mass_audit.py",
             "test_sparse_pulse_mass_obstruction.py", "modular_lap_certificates.py",
             "modular_pulse_filters.py", "flow_grammar_obstruction.py", "snaperz.py")
    return {"description": "Mass-sensitive obstruction to sparse modular lap descriptions with unrestricted clocks",
            "huge_clock_controls": huge_clocks, "injective_clock_product_controls": positive,
            "canonical_positive_controls": canonical, "conditional_bound_scaling": scaling,
            "dense_predicate_boundary": dense,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "No small sparse-pulse description for the actual canonical family has been proved",
                "The theorem bounds injective consecutive intervals, not all distinct rows appearing over an arbitrarily long word",
                "A not_excluded filter result proves neither injectivity nor Snaperz gate consistency",
                "Numerical scaling entries are conditional format bounds, not computed canonical periods",
                "Dense modular interval predicates and unrestricted arithmetic decoders are outside the sparse-pulse theorem",
                "No unconditional exponential growth of p_n or unrestricted counting lower bound is claimed",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
