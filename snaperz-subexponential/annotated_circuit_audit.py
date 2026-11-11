"""Reproduce annotated witness extraction and coordinate-grammar separation."""

import hashlib
import json
from pathlib import Path

from annotated_circuit_obstruction import (SupportWitness, counter_coordinate_grammars,
                                           extract_certified_support, support_mask)
from root_return_circuits import (StoppedCertificate, compile_stopped_graph,
                                  decode_stopped_certificate, evaluate_stopped_circuit,
                                  stopped_prefix_graph)
from snaperz import catalan_number, sweep


def audit():
    comparisons = []
    for width, cut in ((3, 1), (4, 2), (5, 3), (6, 4), (8, 7), (12, 11), (16, 15), (20, 19)):
        graph = stopped_prefix_graph(width, cut)
        horizon = catalan_number(width)
        bare = compile_stopped_graph(graph, horizon)
        annotated = compile_stopped_graph(graph, horizon, support_annotations=True)
        assert isinstance(bare, StoppedCertificate) and isinstance(annotated, StoppedCertificate)
        result = extract_certified_support(annotated)
        assert isinstance(result, SupportWitness)
        root = state = (width,)+(0,)*(width-1)
        masks, visits = [], 0
        while True:
            masks.append(support_mask(state))
            visits += state[-1]
            state = sweep(state)
            if state == root:
                break
        extracted = result.grammar.materialize(result.root)
        assert extracted == tuple(masks)
        contraction = evaluate_stopped_circuit(annotated.circuit, annotated.root, width-cut, horizon)
        decoded = decode_stopped_certificate(annotated, contraction)
        assert decoded["period"] == len(masks) and decoded["epsilon"] == visits % 2
        summary = result.summary()
        lower = max(0, (len(masks)+2*width-6)//(2*width-5)-1)
        assert summary["output_concatenations"] >= lower
        comparisons.append({"width": width, "cut": cut, "horizon": horizon,
                            "bare_construction": bare.summary(),
                            "annotated_construction": annotated.summary(),
                            "extraction": summary, "decoded": decoded,
                            "support_grammar_concatenation_lower_bound": lower,
                            "independent_validation_sweeps": len(masks),
                            "independent_validation_gates": len(masks)*(width-1),
                            "support_word_sha256": hashlib.sha256(json.dumps(extracted).encode()).hexdigest()})
    coordinate_examples = []
    for bits in (4, 8, 16, 32, 64):
        grammar, roots, bounds = counter_coordinate_grammars(bits)
        assert all(grammar.length(root) == 1 << bits for root in roots)
        assert len(grammar.nodes) == (bits*bits+5*bits+4)//2
        coordinate_examples.append(bounds)
    here = Path(__file__).resolve().parent
    names = ("annotated_circuit_obstruction.py", "annotated_circuit_audit.py",
             "root_return_circuits.py", "symbolic_suffix_counting.py", "snaperz.py")
    return {"description": "Single-horizon support-annotation obstruction and its precise escape cases",
            "canonical_extractions": comparisons, "coordinate_grammar_examples": coordinate_examples,
            "source_sha256": {name: hashlib.sha256((here/name).read_bytes()).hexdigest() for name in names},
            "limitations": [
                "The theorem assumes sound prefix paths and accurate per-step joint support annotations",
                "The generic extractor checks suffix paths, not the independent prefix-validity promise",
                "The automatic annotated constructor pays its full prefix enumeration and circuit construction",
                "The bound does not cover circuits carrying only boundary information or arithmetic annotation rules",
                "Coordinate-grammar examples are Catalan erodible state sequences, not claimed sweep trajectories",
                "No exponential canonical-period growth or unrestricted counting lower bound is proved",
            ]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+"\n")
