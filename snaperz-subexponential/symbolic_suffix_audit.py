"""Reproduce generic symbolic suffix counts and charge supplied histories."""

import hashlib
import json
from pathlib import Path

from contact_prefix_completion import canonical_prefix, completion_graph
from snaperz import catalan_number, reference_count
from symbolic_suffix_counting import (BoundaryCircuit, count_boundary_family,
                                      motif_choice_circuit, stitched_prefix_circuit)


def audit():
    prefix_checks = []
    for reference_width, cut in ((3, 1), (4, 2), (18, 17), (20, 17), (20, 18)):
        prefix = canonical_prefix(reference_width, cut)
        assert prefix["status"] == "supplied_prefix"
        circuit = BoundaryCircuit()
        root = circuit.word(zip(*prefix["frontier"]))
        independent = completion_graph(prefix).counts(cut+4)
        reference = reference_count(reference_width)
        results = []
        for width in range(1, 5):
            result = count_boundary_family(circuit, root, width,
                                           initial_height=reference_width-cut)
            assert result["status"] == "complete_exact"
            assert result["total"] == independent[cut+width]
            if width+cut == reference_width:
                assert result["total"] == 1
                assert result["odd"] == reference["epsilon"]
            results.append(result)
        prefix_checks.append({"reference_width": reference_width, "prefix_width": cut,
                              "paid_reference_sweeps": prefix["reference_sweeps"],
                              "paid_reference_gates": prefix["reference_gates"],
                              "independent_parity_oracle_sweeps": reference["period"],
                              "scanned_boundary_letters": prefix["period"],
                              "suffix_results": results})

    repeats = 10**100+1
    circuit, root = motif_choice_circuit(repeats)
    motif_results = []
    for width in range(1, 5):
        result = count_boundary_family(circuit, root, width, initial_height=1,
                                       modulus=2*catalan_number(width+1)+1)
        assert result["status"] == "complete_modular"
        assert result["even_residue"] == 0
        assert result["odd_residue"] == int(width == 1)
        motif_results.append(result)

    circuit = BoundaryCircuit()
    ambiguous = circuit.add(circuit.letter(0, -1), circuit.letter(0, 0))
    root = circuit.power(ambiguous, repeats)
    exact_cap = count_boundary_family(circuit, root, 1, max_integer_bits=128)
    modular = count_boundary_family(circuit, root, 1, modulus=5, max_integer_bits=128)
    assert exact_cap["status"] == "integer_budget"
    assert modular["status"] == "complete_modular" and modular["odd_residue"] == 1

    delay = 10**100
    circuit = BoundaryCircuit()
    block = circuit.join(circuit.letter(-2, 2), circuit.power(circuit.letter(0, -1), delay+1))
    block = circuit.join(block, circuit.word(((0, 0), (1, -1), (1, -1), (0, -1))))
    root = circuit.power(block, repeats)
    delayed = count_boundary_family(circuit, root, 2)
    assert delayed["status"] == "complete_exact" and delayed["odd"] == 1 and delayed["even"] == 0
    assert delayed["temporal_length"] == (delay+6)*repeats

    circuit, root, charges = stitched_prefix_circuit(17, 20, (18, 19), 10**100)
    stitched = count_boundary_family(circuit, root, 3, initial_height=0, modulus=29)
    assert stitched["status"] == "complete_modular" and stitched["total_residue"] == 0

    here = Path(__file__).resolve().parent
    names = ("symbolic_suffix_counting.py", "symbolic_suffix_audit.py",
             "fixed_lookahead_obstruction.py", "contact_prefix_completion.py", "snaperz.py")
    return {"description": "Exact and modular suffix contractions of compressed boundary families",
            "fixed_prefix_cross_checks": prefix_checks,
            "huge_motif_choice_family": {"binary_choices": repeats, "results": motif_results,
                "exact_recovery_bound": 1,
                "bound_proof": "contact-profile-obstruction.md: only all-low has a one-cell suffix; others have none"},
            "integer_growth_control": {"exact_capped": exact_cap, "modular": modular,
                "exact_recovery_bound": 1,
                "bound_proof": "symbolic-suffix-counting.md section 4: only the all-inactive word on suffix (1) contacts"},
            "huge_delayed_single_word": delayed,
            "stitched_rooted_family": {**charges, "result": stitched,
                "exact_recovery_bound": catalan_number(4),
                "bound_proof": "common all-one initial prefix and unambiguous equal-length blocks; deterministic full dynamics"},
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "The generic modular evaluator returns residues; exact recovery uses the separately proved bounds",
                "Addition counts derivations; distinct-word counting requires unambiguity",
                "Canonical reference histories in the fixed-prefix and stitched cases are paid in full",
                "Suffix-width cost remains exponential and input-circuit construction is not free",
                "Parity is measured over the supplied word length, which need not be the primitive period",
                "No small circuit constructor for unknown canonical histories or subexponential pulse counter is established",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
