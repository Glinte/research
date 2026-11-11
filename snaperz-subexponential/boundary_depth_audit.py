"""Symbolic controls for learning boundary induction rules.

No trajectories, supplied endpoints, or physical period labels are used.
The all-word positive-depth bound is proved in boundary-depth-ceiling.md;
enumeration here is a finite implementation check, not its proof.
"""

from collections import Counter
from itertools import product
import json
import sys

from boundary_word_induction import Op, Unsupported, induce_word, lift_word, simplify


def rotate_tail(word):
    """Conjugate by the leading P power, which fixes every canonical root."""
    word = simplify(word)
    if word and word[0].name == "P":
        return simplify(word[1:] + word[:1])
    return word


def induction_trace(word, max_levels=16, normalize_tail=False):
    """Report symbolic reductions and explicit failures, never a period claim."""
    if type(max_levels) is not int or max_levels < 0:
        raise ValueError("a nonnegative induction budget is required")
    word = simplify(word)
    layers = []
    maximum_instructions = len(word)
    source_step_factor = 1
    for level in range(max_levels + 1):
        if normalize_tail:
            word = rotate_tail(word)
        result = {"successful_levels": level, "source_step_factor": source_step_factor,
                  "maximum_instructions": maximum_instructions, "layers": layers,
                  "residual_word": [(op.name, op.exponent) for op in word]}
        if all(op.name == "P" for op in word):
            return dict(result, status="tail_only")
        if level == max_levels:
            return dict(result, status="level_limit")
        try:
            reduced = induce_word(word)
        except Unsupported as error:
            return dict(result, status="unsupported", reason=str(error))
        layers.append({"input_instructions": len(word),
                       "output_instructions": len(reduced["word"]),
                       "source_steps": reduced["source_steps"]})
        source_step_factor *= reduced["source_steps"]
        word = reduced["word"]
        maximum_instructions = max(maximum_instructions, len(word))


def positive_audit(max_length=9, normalize_tail=False):
    if type(max_length) is not int or max_length < 1:
        raise ValueError("a positive word-length budget is required")
    histogram = Counter()
    alphabet = tuple(Op(name) for name in ("A", "P", "E"))
    for length in range(1, max_length + 1):
        for word in product(alphabet, repeat=length):
            if not any(op.name == "E" for op in word):
                continue
            trace = induction_trace(word, max_levels=4, normalize_tail=normalize_tail)
            if trace["status"] != "unsupported":
                raise AssertionError((word, trace))
            histogram[trace["successful_levels"]] += 1
    return {"maximum_unit_word_length": max_length,
            "normalize_tail": normalize_tail, "words": sum(histogram.values()),
            "depth_histogram": dict(sorted(histogram.items()))}


def audit():
    signed = [(Op("P"), Op("E", -1), Op("E", -1)),
              (Op("P", 3), Op("E", -1), Op("P", -1), Op("E", -1))]
    lifts = []
    word = (Op("A"),)
    for level in range(11):
        trace = induction_trace(word, normalize_tail=True)
        assert trace["successful_levels"] == level
        assert trace["source_step_factor"] == 1
        assert trace["residual_word"] == [("A", 1)]
        lifts.append({"lift_levels": level, "input_instructions": len(word),
                      "trace": trace})
        word = lift_word(word)
    return {"positive": [positive_audit(normalize_tail=choice) for choice in (False, True)],
            "signed_controls": [induction_trace(w, normalize_tail=True) for w in signed],
            "lift_controls": lifts,
            "scope": "symbolic compiler controls; no new canonical counting algorithm"}


if __name__ == "__main__":
    result = audit()
    payload = json.dumps(result, indent=2) + "\n"
    if len(sys.argv) == 2:
        with open(sys.argv[1], "w") as output:
            output.write(payload)
    else:
        print(payload, end="")
