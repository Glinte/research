"""Audit compressed coordinate verification, with every explicit source lap charged."""

import hashlib
import json
from pathlib import Path
from random import Random

from annotated_circuit_obstruction import WordGrammar
from coordinate_lap_certificates import (LapCertificate, block_streams, explicit_cycle,
                                         reference_certificate, sparse_defect_certificate, verify_lap)
from snaperz import catalan_number, height, sweep


class PointOneRandom(Random):
    """Intentional aggregate-only negative control; not sound randomness."""
    def randrange(self, *args, **kwargs):
        if len(args) == 2 and args[1] > 1000:
            return 1
        return super().randrange(*args, **kwargs)


def audit():
    comparisons = []
    for n in (*range(1, 13), 16, 20):
        certificate = reference_certificate(n)
        seed = 1000+n
        result = verify_lap(certificate, security_bits=64, rng=Random(seed))
        # Independent midpoint readout, not the section-parity builder's formula.
        rows = explicit_cycle((n,)+(0,)*(n-1))
        period = len(rows)
        epsilon = int(period % 2 == 0 and height(rows[period//2]) == 1)
        expected = {"period": period, "epsilon": epsilon, "pulses": (1+epsilon)*period-n+1}
        assert result["status"] == "accepted_probabilistically"
        assert all(result[key] == value for key, value in expected.items())
        assert (result["false_acceptance_bound_if_fresh_uniform"]["numerator"]*(1 << 64)
                <= result["false_acceptance_bound_if_fresh_uniform"]["denominator"])
        comparisons.append({"width": n, "seed": seed, "construction": certificate.construction,
                            "independent_validation_sweeps": period,
                            "independent_validation_gates": period*(n-1), "verification": result})

    n = 16
    canonical = explicit_cycle((n,)+(0,)*(n-1))
    foreign = explicit_cycle((1, 1, 1, 1, 3, 1, 0, 0, 3, 1, 0, 2, 0, 2, 0, 0))
    assert len(canonical) == 466 and len(foreign) == 132
    # The contact characterization proves every foreign row is erodible.
    contacts = [min(sum(row[:i])-i for row in foreign) for i in range(1, n)]
    assert contacts == [0]*(n-1)
    assert max(row[0] for row in foreign) < n
    repetitions = (catalan_number(n)-len(canonical))//len(foreign)
    length = len(canonical)+repetitions*len(foreign)
    grammar = WordGrammar()
    first, second = block_streams(grammar, canonical), block_streams(grammar, foreign)
    roots = {name: grammar.join(root, grammar.power(second[name], repetitions))
             for name, root in first.items()}
    certificate = LapCertificate(n, length, grammar, roots, {})
    assert sweep(canonical[-1]) != foreign[0] and sweep(foreign[-1]) != canonical[0]
    defects = [len(canonical)-1, length-1]
    results = []
    for seed in (16132, 42, 0):
        result = verify_lap(certificate, security_bits=64, rng=Random(seed))
        assert result["status"] == "rejected" and result["reason"] == "violated_identity"
        assert result["witness"]["time"] in defects
        witness = result["witness"]
        assert witness["integer_residual"] == witness["constant"]+sum(
            term["coefficient"]*grammar.at(roots[term["stream"]], term["time"])
            for term in witness["operands"])
        results.append({"seed": seed, "verification": result})
    aggregate = verify_lap(certificate, security_bits=64, rng=PointOneRandom(16132))
    assert aggregate["status"] == "accepted_probabilistically"
    cap = verify_lap(certificate, rng=Random(16132), max_algebra_operations=1)
    assert cap["status"] == "inconclusive" and "period" not in cap
    bad = {"width": n, "horizon": length, "Catalan_bound": catalan_number(n),
           "foreign_root": foreign[0], "foreign_period": len(foreign),
           "foreign_prefix_surplus_minima": contacts, "foreign_max_head": max(row[0] for row in foreign),
           "repetitions": repetitions, "bad_transition_positions": defects,
           "uniform_transition_sample_detection_probability": {"numerator": 2, "denominator": length},
           "allocated_grammar_nodes": len(grammar.nodes), "streams": len(roots),
           "source_construction": {"reference_sweeps": len(canonical)+len(foreign),
                                   "reference_gates": (len(canonical)+len(foreign))*(n-1),
                                   "certificate_gates": (len(canonical)+len(foreign))*(n-1),
                                   "scanned_signal_values": (len(canonical)+len(foreign))*len(roots),
                                   "contact_prefix_checks": len(foreign)*(n-1)},
           "random_checks": results, "fixed_point_one_control": aggregate, "budget_control": cap}
    asymptotic_controls = []
    for n in (4, 16, 32, 64):
        candidate = sparse_defect_certificate(n)
        verification = verify_lap(candidate, security_bits=64, rng=Random(2000+n))
        assert verification["status"] == "rejected"
        assert verification["witness"]["time"] in (n-1, candidate.horizon-1)
        assert not candidate.construction["canonical_lap_enumerated"]
        assert catalan_number(n)-2 <= candidate.horizon <= catalan_number(n)
        asymptotic_controls.append({"width": n, "horizon": candidate.horizon, "seed": 2000+n,
                                    "bad_transition_positions": [n-1, candidate.horizon-1],
                                    "construction": candidate.construction, "verification": verification})
    here = Path(__file__).resolve().parent
    names = ("coordinate_lap_certificates.py", "coordinate_lap_audit.py",
             "test_coordinate_lap_certificates.py", "annotated_circuit_obstruction.py", "snaperz.py")
    return {"description": "One-sided algebraic verification of separately compressed canonical lap certificates",
            "canonical_comparisons": comparisons, "rare_defect_control": bad,
            "polynomial_construction_defect_family": asymptotic_controls,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "No bound or fast constructor for canonical coordinate and auxiliary grammar size is proved",
                "Canonical audit certificates are built only after paid complete reference simulation",
                "The probability theorem uses fresh uniform randomness after the certificate is fixed",
                "Recorded seeds reproduce finite checks and do not give adversarial soundness",
                "The deliberately fixed point z=1 accepts the two-defect control by cancellation",
                "The field is exactly certified; accepted count certificates still have bounded false-positive error",
                "A resource cap is inconclusive, never a valid count",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
