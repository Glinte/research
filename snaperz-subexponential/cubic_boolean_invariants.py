"""Exact discovery of low-degree Boolean invariants, with a uniform control.

Finite ranks exhaust the chosen feature class only at the audited widths.
The four-cell invariant and its known tower-domain interpretation have a
separate all-length proof in cubic-boolean-invariants.md.
"""

from itertools import combinations, product
import json
from pathlib import Path
import time

from matrix_spectral_controls import block_diagonal, color_parameters, spectral_block, trace
from snaperz import states, sweep
from template_synthesis import prefix_color


def second_color(state):
    b, c, d = state[1:4]
    return int(not ((c == 1 and b != 0) or (d == 0 and (b == 0 or c == 0))))


def root_patterns(state):
    """The common zero level set, as six disjoint four-cell patterns."""
    a, b, c, d = state[:4]
    return ((a >= 4 and b == c == d == 0) or
            (a >= 3 and b == 1 and c == d == 0) or
            (a >= 2 and b == c == 1 and d == 0) or
            (a >= 1 and b == c == 1 and d >= 1) or
            (a == 2 and b == 0 and c >= 2 and d == 0) or
            (a == 1 and b >= 3 and c == d == 0))


# A term ((i,a),...) is the product of indicators [x_i=a]; terms are XORed.
# The third nonconstant function is chi*(1-eta), using Catalan prefix
# constraints to reduce its degree to three.
ANF = {
    "chi": [(), ((1, 1),), ((0, 2), (1, 0)), ((0, 1), (2, 0)), ((1, 0), (2, 0))],
    "eta": [(), ((2, 1),), ((1, 0), (2, 1)), ((1, 0), (3, 0)),
            ((2, 0), (3, 0)), ((1, 0), (2, 0), (3, 0))],
    "chi_and_not_eta": [((0, 2), (1, 0), (3, 0)), ((0, 1), (2, 0), (3, 0)),
                        ((1, 1), (2, 0), (3, 0)), ((1, 0), (2, 1)),
                        ((1, 1), (2, 1)), ((1, 0), (3, 0)),
                        ((2, 0), (3, 0)), ((2, 1),)],
}


def evaluate_anf(terms, state):
    return sum(all(state[i] == a for i, a in term) for term in terms) % 2


def prefix_admissible(prefix):
    total = 0
    for i, a in enumerate(prefix, 1):
        total += a
        if total < i:
            return False
    return True


def category_certificate():
    """0,1,2,3,>=4 suffice; the right neighbor cannot affect [output d=0]."""
    cases = []
    for prefix in product(range(5), repeat=4):
        if not prefix_admissible(prefix):
            continue
        source = prefix + (0,)
        target = sweep(source)
        chi, eta = prefix_color(prefix[:3]), second_color(prefix)
        assert second_color(target) == eta
        assert evaluate_anf(ANF["chi"], source) == chi
        assert evaluate_anf(ANF["eta"], source) == eta
        assert evaluate_anf(ANF["chi_and_not_eta"], source) == chi * (1 - eta)
        assert root_patterns(source) == (chi == eta == 0)
        cases.append({"prefix": prefix, "next_first_four": target[:4], "chi": chi, "eta": eta})
    return cases


def joint_spectral_matrix(state):
    b, c, d = state[1:4]
    eta_parameters = ((2 * int(b == 0), 1, int(d > 0)),
                      (2 * int(b > 0), int(c == 0), int(d > 0)),
                      (2 * int(b > 0), int(c >= 2), 1))
    return block_diagonal([spectral_block(*p) for p in (*color_parameters(state), *eta_parameters)])


class BinaryRows:
    def __init__(self):
        self.pivots, self.xors = {}, 0

    def add(self, row):
        while row:
            pivot = row.bit_length() - 1
            if pivot not in self.pivots:
                self.pivots[pivot] = row
                return
            row ^= self.pivots[pivot]
            self.xors += 1


def feature_monomials(n):
    monomials = [()]
    for degree in range(1, 4):
        for positions in combinations(range(n), degree):
            monomials.extend(tuple(3*i + a for i, a in zip(positions, symbols))
                             for symbols in product(range(3), repeat=degree))
    return monomials


def exhaustive_rank(n):
    start = time.monotonic()
    monomials = feature_monomials(n)
    lookup = {m: 1 << i for i, m in enumerate(monomials)}

    def feature_row(state):
        active = [3*i + a for i, a in enumerate(state) if a < 3]
        return 1 | sum(lookup[m] for degree in range(1, 4) for m in combinations(active, degree))

    evaluation, difference, color_values = BinaryRows(), BinaryRows(), BinaryRows()
    count = 0
    for state in states(n):
        after = sweep(state)
        row = feature_row(state)
        evaluation.add(row)
        difference.add(row ^ feature_row(after))
        chi, eta = prefix_color(state[:3]), second_color(state)
        assert eta == second_color(after)
        for name, value in (("chi", chi), ("eta", eta), ("chi_and_not_eta", chi * (1-eta))):
            assert evaluate_anf(ANF[name], state) == value
        color_values.add(1 | chi << 1 | eta << 2 | (chi * (1-eta)) << 3)
        count += 1
    invariants = len(evaluation.pivots) - len(difference.pivots)
    assert len(color_values.pivots) <= invariants
    return {"width": n, "states": count, "features": len(monomials),
            "evaluation_rank": len(evaluation.pivots), "difference_rank": len(difference.pivots),
            "invariant_function_dimension": invariants,
            "known_joint_color_dimension": len(color_values.pivots),
            "no_additional_invariant_in_this_class": invariants == len(color_values.pivots),
            "rank_xors": evaluation.xors + difference.xors,
            "literal_sweeps": count, "literal_gate_evaluations": count * (n-1),
            "feature_evaluations": 2 * count, "seconds": time.monotonic() - start}


def discover_basis(n=9):
    """Extract a small independent set of actual nonconstant kernel functions."""
    monomials = feature_monomials(n)
    lookup = {m: 1 << i for i, m in enumerate(monomials)}
    inputs, values, equations = list(states(n)), [], BinaryRows()

    def row(state):
        active = [3*i + a for i, a in enumerate(state) if a < 3]
        return 1 | sum(lookup[m] for d in range(1, 4) for m in combinations(active, d))

    for state in inputs:
        value = row(state)
        values.append(value)
        equations.add(value ^ row(sweep(state)))
    functions, all_ones, kernel_vectors = {}, (1 << len(inputs)) - 1, 0
    for free in range(len(monomials)):
        if free in equations.pivots:
            continue
        kernel_vectors += 1
        coefficients = 1 << free
        for pivot, equation in sorted(equations.pivots.items()):
            if (equation & coefficients).bit_count() % 2:
                coefficients ^= 1 << pivot
        output = sum(1 << i for i, value in enumerate(values)
                     if (value & coefficients).bit_count() % 2)
        if output & 1:
            output ^= all_ones
            coefficients ^= 1
        if output and (output not in functions or coefficients.bit_count() < functions[output].bit_count()):
            functions[output] = coefficients
    span, selected = BinaryRows(), []
    for output, coefficients in sorted(functions.items(), key=lambda pair: pair[1].bit_count()):
        previous = len(span.pivots)
        span.add(output)
        if len(span.pivots) == previous:
            continue
        table = {}
        for i, state in enumerate(inputs):
            key = str(prefix_color(state[:3])) + str(second_color(state))
            value = (output >> i) & 1
            assert key not in table or table[key] == value
            table[key] = value
        selected.append({"terms": [[(v // 3, v % 3) for v in term]
                                    for i, term in enumerate(monomials) if coefficients >> i & 1],
                         "joint_color_truth_table": table, "one_states": output.bit_count()})
    return {"width": n, "normalization": "subtract value at lexicographically first state",
            "selected_nonconstant_functions": selected,
            "work": {"states": len(inputs), "literal_sweeps": len(inputs),
                     "literal_gate_evaluations": len(inputs) * (n-1),
                     "feature_evaluations": 2 * len(inputs),
                     "equation_elimination_xors": equations.xors,
                     "kernel_vectors": kernel_vectors,
                     "kernel_backsubstitution_parity_tests": kernel_vectors * len(equations.pivots),
                     "function_evaluation_parity_tests": kernel_vectors * len(inputs),
                     "function_basis_elimination_xors": span.xors}}


def audit():
    from canonical_tower_restriction import decode, invariant_size
    from boundary_word_induction import Unsupported
    cases = category_certificate()
    domain_checks = []
    for n in range(4, 10):
        selected, checked = 0, 0
        for state in states(n):
            expected = prefix_color(state[:3]) == second_color(state) == 0
            try:
                decode(state)
                actual = True
            except Unsupported:
                actual = False
            assert expected == actual == root_patterns(state)
            assert trace(joint_spectral_matrix(state)) == 24 + prefix_color(state[:3]) + 2*second_color(state)
            selected += expected
            checked += 1
        assert selected == invariant_size(n)
        domain_checks.append({"width": n, "states_checked": checked, "root_levelset": selected})
    return {"scope": "exact finite invariant discovery and a uniform known-domain recovery control",
            "feature_class": "F2 polynomials of degree <=3 in [x_i=0], [x_i=1], [x_i=2]",
            "category_cases": cases, "normal_forms": ANF,
            "kernel_discovery": discover_basis(),
            "ranks": [exhaustive_rank(n) for n in range(5, 12)],
            "tower_domain_comparison": domain_checks,
            "limitations": ["rank exhaustion applies only at the listed widths",
                            "the joint root level set is the previously known three-coordinate restriction",
                            "no new invariant information inside that level set or fast counter"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + "\n")
