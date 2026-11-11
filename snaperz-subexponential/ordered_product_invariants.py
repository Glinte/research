"""Group-word certificates for exact ordered-product invariants.

No commutation or matrix dimension is assumed. Each certificate eliminates
one generator using a relation in which it occurs exactly once. The
all-length induction is written in ordered-product-invariants.md.
"""

from collections import Counter
import json
from pathlib import Path

from snaperz import states, sweep
from template_synthesis import Template, catalan_domain, prefix_color


def inverse(word):
    return tuple(-letter for letter in reversed(word))


def reduce_word(word):
    stack = []
    for letter in word:
        if not isinstance(letter, int) or letter == 0:
            raise ValueError("signed nonzero generator numbers required")
        if stack and stack[-1] == -letter:
            stack.pop()
        else:
            stack.append(letter)
    return tuple(stack)


def relation_reduce(word):
    """Free cancellation and removing a conjugating prefix preserve w=1."""
    word = reduce_word(word)
    start, end = 0, len(word)
    while end - start > 1 and word[start] == -word[end - 1]:
        start, end = start + 1, end - 1
    return word[start:end]


def normalize_relations(relations):
    return sorted({relation_reduce(w) for w in relations} - {()}, key=lambda w: (len(w), w))


def path_word(template, state):
    node, word = template.root, []
    for a in state:
        feature = template.features.get((node, a))
        if feature is not None:
            word.append(feature + 1)
        node = template.branches[node][a]
    return tuple(word)


def presentation(n, color=None):
    diagram, domain = catalan_domain(n, color=color)
    template = Template(diagram, domain)
    inputs = [x for x in states(n) if color is None or n < 3 or prefix_color(x[:3]) == color]
    relations = [path_word(template, x) + inverse(path_word(template, sweep(x))) for x in inputs]
    return template, inputs, normalize_relations(relations)


def solve_letter(relation, generator):
    positions = [i for i, letter in enumerate(relation) if abs(letter) == generator]
    if len(positions) != 1:
        raise ValueError("elimination requires exactly one occurrence")
    i = positions[0]
    left, right = relation[:i], relation[i + 1:]
    return reduce_word(inverse(left) + inverse(right) if relation[i] > 0 else right + left)


def substitute(word, generator, replacement):
    neg = inverse(replacement)
    return reduce_word(letter for x in word for letter in
                       (replacement if x == generator else neg if x == -generator else (x,)))


def eliminate(generators, relations):
    live = set(range(1, generators + 1))
    relations, steps = normalize_relations(relations), []
    while True:
        choice = None
        for relation in relations:
            counts = Counter(abs(x) for x in relation)
            eligible = [g for g, count in counts.items() if count == 1]
            if eligible:
                choice = relation, min(eligible)
                break
        if choice is None:
            break
        relation, generator = choice
        replacement = solve_letter(relation, generator)
        steps.append({"relation": relation, "generator": generator, "replacement": replacement})
        relations = normalize_relations(substitute(w, generator, replacement) for w in relations)
        live.remove(generator)
    return {"steps": steps, "remaining_generators": sorted(live),
            "remaining_relations": relations, "trivial": not live}


def verify_certificate(generators, initial, certificate):
    """Replay eliminations; checking the witness does not run a group solver."""
    live = set(range(1, generators + 1))
    relations = normalize_relations(initial)
    for step in certificate["steps"]:
        relation = tuple(step["relation"])
        generator = step["generator"]
        replacement = tuple(step["replacement"])
        if generator not in live or relation not in relations:
            raise AssertionError("elimination does not cite a current relation")
        if sum(abs(x) == generator for x in relation) != 1:
            raise AssertionError("generator is not uniquely solvable")
        if any(abs(x) not in live - {generator} for x in replacement):
            raise AssertionError("replacement uses an unavailable generator")
        if substitute(relation, generator, replacement):
            raise AssertionError("replacement does not satisfy its defining relation")
        # Unique occurrence and this free-word identity establish the claimed
        # solution in every group, without assuming its factors commute.
        relations = normalize_relations(substitute(w, generator, replacement) for w in relations)
        live.remove(generator)
    if (sorted(live) != certificate["remaining_generators"] or
            relations != [tuple(w) for w in certificate["remaining_relations"]] or
            bool(certificate["trivial"]) != (not live)):
        raise AssertionError("wrong final presentation")
    if not live and relations:
        raise AssertionError("nonempty word without generators")


def audit():
    bases, checks = [], []
    for color in (None, 0):
        for n in range(2, 9):
            template, inputs, relations = presentation(n, color)
            certificate = eliminate(template.variables, relations)
            verify_certificate(template.variables, relations, certificate)
            assert certificate["trivial"] == (n != 4)
            if n == 4:
                [g] = certificate["remaining_generators"]
                assert set(certificate["remaining_relations"]) == {(g, g), (-g, -g)}
            checks.append({"width": n, "color": color, "inputs": len(inputs),
                           "generators": template.variables, "eliminations": len(certificate["steps"]),
                           "remaining_generators": certificate["remaining_generators"],
                           "remaining_relations": certificate["remaining_relations"]})
            if n in (4, 5, 6):
                bases.append({"width": n, "color": color, "generators": template.variables,
                              "relations": relations, "certificate": certificate})
    return {"scope": "finite group-word certificates for the all-length exact-product theorem",
            "base_presentations": bases, "audit": checks,
            "limitations": ["the whole product must be invariant, not only its spectrum",
                            "edge labels use the prefix-sum graph or minimal root-color graph",
                            "no canonical counting lower bound or new counter"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + "\n")
