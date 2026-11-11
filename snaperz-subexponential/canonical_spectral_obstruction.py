"""Exact root-edge audits for canonical unitary/orthogonal encodings."""

from collections import Counter
from itertools import permutations, product
import json
from pathlib import Path


class SignedPermutationGroup:
    """Integral orthogonal matrices, stored by their signed basis images."""

    def __init__(self, dimension):
        self.dimension = dimension
        self.elements = [(perm, signs) for perm in permutations(range(dimension))
                         for signs in product((-1, 1), repeat=dimension)]
        self.index = {element: i for i, element in enumerate(self.elements)}
        self.identity = self.index[(tuple(range(dimension)), (1,)*dimension)]
        self.product = [[self.index[self.multiply(a, b)] for b in self.elements]
                        for a in self.elements]
        self.inverse = [next(j for j, value in enumerate(row) if value == self.identity)
                        for row in self.product]
        self.traces = [sum(sign for i, (j, sign) in enumerate(zip(perm, signs)) if i == j)
                       for perm, signs in self.elements]

    @staticmethod
    def multiply(left, right):
        p, s = left
        q, t = right
        return tuple(p[q[i]] for i in range(len(p))), tuple(t[i]*s[q[i]] for i in range(len(p)))

    def matrix(self, element):
        perm, signs = self.elements[element]
        return tuple(tuple(signs[j] if perm[j] == i else 0 for j in range(self.dimension))
                     for i in range(self.dimension))

    def powers(self, element, bound):
        powers = [self.identity]
        for _ in range(bound):
            powers.append(self.product[powers[-1]][element])
        return powers

    def first_root_edge_failure(self, u, v):
        """The proved d^2 trace certificate; no orbit is constructed."""
        bound = self.dimension**2
        up, vp = self.powers(u, bound), self.powers(v, bound)
        for width in range(2, bound+1):
            root = self.product[up[width]][vp[width]]
            after = self.product[self.product[self.product[up[width-1]][v]][u]][vp[width-1]]
            if self.traces[root] != self.traces[after]:
                return {"width": width, "root_trace": self.traces[root],
                        "first_image_trace": self.traces[after]}
        return None


def audit(dimension):
    group = SignedPermutationGroup(dimension)
    failures, commuting, examples = Counter(), 0, {}
    for u in range(len(group.elements)):
        for v in range(len(group.elements)):
            commutes = group.product[u][v] == group.product[v][u]
            failure = group.first_root_edge_failure(u, v)
            assert (failure is None) == commutes
            if commutes:
                commuting += 1
            else:
                width = failure["width"]
                failures[width] += 1
                examples.setdefault(width, {"u": group.matrix(u), "v": group.matrix(v), **failure})
    return {"dimension": dimension, "group_order": len(group.elements),
            "ordered_pairs": len(group.elements)**2, "certificate_maximum_width": dimension**2,
            "commuting_pairs": commuting, "noncommuting_pairs": sum(failures.values()),
            "first_failure_width_counts": dict(sorted(failures.items())),
            "representative_failures": [examples[k] for k in sorted(examples)]}


def binary_three_dimensional_audit():
    from uniform_spectral_obstruction import BinaryGeneralLinear
    group = BinaryGeneralLinear(3)
    counts, examples = Counter(), {}
    unipotent_pairs = constant_pairs = 0
    insufficient_unipotence = None
    for u, v, multiplicity in group.pair_classes():
        c = group.product[group.product[group.product[group.inverse[u]][v]][u]][group.inverse[v]]
        unipotent = group.spectra[c] == (1, 1, 1, 1)
        unipotent_pairs += multiplicity*unipotent
        failure = None
        for n in range(2, 10):
            root = group.product[group.power(u, n)][group.power(v, n)]
            after = group.product[group.product[group.product[group.power(u, n-1)][v]][u]][group.power(v, n-1)]
            if group.spectra[root] != group.spectra[after]:
                failure = {"width": n, "root_spectrum": group.spectra[root],
                           "first_image_spectrum": group.spectra[after]}
                break
        constant = all(group.spectra[a] == group.spectra[b] for a, b in group.dyck_range(u, v))
        assert (failure is None) == constant
        if constant:
            constant_pairs += multiplicity
        else:
            counts[failure["width"]] += multiplicity
            record = {"u": group.matrices[u], "v": group.matrices[v],
                      "row_encoding": "bit masks over F_2", **failure}
            examples.setdefault(failure["width"], record)
            if unipotent and insufficient_unipotence is None:
                insufficient_unipotence = {**record, "commutator": group.matrices[c],
                                          "commutator_spectrum": group.spectra[c]}
    return {"group_order": len(group.matrices), "ordered_pairs": len(group.matrices)**2,
            "unipotent_commutator_pairs": unipotent_pairs,
            "all_width_constant_spectrum_pairs": constant_pairs,
            "first_root_edge_failure_width_counts": dict(sorted(counts.items())),
            "representative_failures": [examples[k] for k in sorted(examples)],
            "unipotence_is_not_sufficient": insufficient_unipotence}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    result = {"theorem": "canonical root-edge trace conservation through width d^2 forces fixed unitary factors to commute",
              "scope": "trace or full spectrum, fixed factors across widths; arbitrary polynomial readouts are not covered",
              "exact_orthogonal_controls": [audit(n) for n in (2, 3, 4)],
              "binary_three_dimensional_control": binary_three_dimensional_audit(),
              "limitations": ["no general counting lower bound",
                              "unipotent nonidentity commutators are possible for nonunitary factors",
                              "finite-dimensional approximate training losses do not prove the uniform error hypothesis"]}
    Path(parser.parse_args().output).write_text(json.dumps(result, indent=2)+"\n")
