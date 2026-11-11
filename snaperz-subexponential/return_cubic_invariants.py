"""Exact cubic feature audit on the certified sixteen-cell return map.

This enumerates the entire Catalan domain. Orbit tables accelerate the
fixed powers only after charging their full exponential construction.
"""

from itertools import combinations
import json
from pathlib import Path
import time

from arithmetic_return_family import Family, exchange, work_ledger
from cubic_boolean_invariants import BinaryRows, feature_monomials, second_color
from return_program_search import PowerOrbits
from scalar_counter import streaming_count
from snaperz import states
from template_synthesis import prefix_color


def return_table(n):
    inputs = list(states(n))
    indices = {x: i for i, x in enumerate(inputs)}
    a, p = PowerOrbits("A", len(inputs) + 1), PowerOrbits("P", len(inputs) + 1)
    work = work_ledger()
    table = [indices[p.power(a.power(exchange(x, work), 435), 31)] for x in inputs]
    assert sorted(table) == list(range(len(inputs)))
    assert len(a.locations) == len(p.locations) == len(inputs)
    return inputs, table, {"ordinary_power_table": a.statistics(),
                           "tail_power_table": p.statistics(), "exchange": work,
                           "power_lookups": 2 * len(inputs)}


def feature_rows(inputs):
    monomials = feature_monomials(len(inputs[0]))
    lookup = {m: 1 << i for i, m in enumerate(monomials)}
    rows = []
    for state in inputs:
        active = [3*i + a for i, a in enumerate(state) if a < 3]
        rows.append(1 | sum(lookup[m] for degree in range(1, 4)
                            for m in combinations(active, degree)))
    return monomials, rows


def extract_functions(monomials, rows, equations, root_index):
    """Quotient coefficient nullity by zero functions and constants."""
    all_ones, functions, kernel_vectors = (1 << len(rows)) - 1, {}, 0
    for free in range(len(monomials)):
        if free in equations.pivots:
            continue
        kernel_vectors += 1
        coefficients = 1 << free
        for pivot, equation in sorted(equations.pivots.items()):
            if (equation & coefficients).bit_count() % 2:
                coefficients ^= 1 << pivot
        output = sum(1 << i for i, value in enumerate(rows)
                     if (value & coefficients).bit_count() % 2)
        if output >> root_index & 1:
            output ^= all_ones
            coefficients ^= 1
        if output and (output not in functions or
                       coefficients.bit_count() < functions[output].bit_count()):
            functions[output] = coefficients
    span, selected = BinaryRows(), []
    for output, coefficients in sorted(functions.items(), key=lambda item: item[1].bit_count()):
        before = len(span.pivots)
        span.add(output)
        if len(span.pivots) > before:
            selected.append((output, coefficients))
    return selected, {"kernel_vectors": kernel_vectors,
                      "kernel_backsubstitution_parity_tests": kernel_vectors * len(equations.pivots),
                      "function_evaluation_parity_tests": kernel_vectors * len(rows),
                      "function_basis_xors": span.xors}


def audit_width(n, extract=False):
    started = time.monotonic()
    inputs, table, table_work = return_table(n)
    monomials, rows = feature_rows(inputs)
    evaluation, difference = BinaryRows(), BinaryRows()
    for i, row in enumerate(rows):
        evaluation.add(row)
        difference.add(row ^ rows[table[i]])
    dimension = len(evaluation.pivots) - len(difference.pivots)
    root = inputs.index((n,) + (0,) * (n-1))
    current, steps, elapsed = root, 0, 0
    while not steps or current != root:
        elapsed += inputs[current][0] + 466
        current = table[current]
        steps += 1
        assert steps <= len(inputs)
    physical = streaming_count(n + 16)
    assert physical["status"] == "verified" and physical["period"] == elapsed

    # A separate evaluator literally executes all 435 ordinary and 31 tail
    # sweeps per checked transition; it does not use either power table.
    check_indices = (range(len(inputs)) if n <= 6 else
                     sorted({0, root, *(i * (len(inputs)-1) // 16 for i in range(17))}))
    check_work = work_ledger()
    for i in check_indices:
        target, clock = Family(31, 435).step(inputs[i], check_work)
        assert target == inputs[table[i]] and clock == inputs[i][0] + 466
    record = {"residual_width": n, "physical_width": n + 16,
              "states": len(inputs), "features": len(monomials),
              "evaluation_rank": len(evaluation.pivots),
              "difference_rank": len(difference.pivots),
              "invariant_function_dimension": dimension,
              "root_return_steps": steps, "root_physical_period": elapsed,
              "independent_physical_counter": physical,
              "construction_work": table_work,
              "feature_evaluations": len(inputs),
              "rank_xors": evaluation.xors + difference.xors,
              "literal_family_checks": len(check_indices),
              "literal_family_check_work": check_work}
    if n >= 4:
        record["old_chi_changes"] = sum(prefix_color(x[:3]) != prefix_color(inputs[j][:3])
                                        for x, j in zip(inputs, table))
        record["old_eta_changes"] = sum(second_color(x) != second_color(inputs[j])
                                        for x, j in zip(inputs, table))
    if extract:
        selected, extraction_work = extract_functions(monomials, rows, difference, root)
        assert len(selected) == dimension - 1
        functions, excluded = [], 0
        for output, coefficients in selected:
            support = [i for i in range(len(inputs)) if output >> i & 1]
            assert all((output >> i & 1) == (output >> table[i] & 1) for i in range(len(inputs)))
            excluded |= output
            functions.append({"terms": [[(v // 3, v % 3) for v in term]
                                          for i, term in enumerate(monomials) if coefficients >> i & 1],
                              "support_size": len(support),
                              "support_states": [inputs[i] for i in support],
                              "support_is_fixed_points": all(table[i] == i for i in support)})
        record["root_fiber_size"] = len(inputs) - excluded.bit_count()
        record["nonconstant_basis"] = functions
        record["extraction_work"] = extraction_work
    record["seconds"] = time.monotonic() - started
    return record


def audit():
    return {"map": "F_(31,435) = P^31 A^435 E; clock = input head + 466",
            "feature_class": "F2 degree <=3 in [x_i=0], [x_i=1], [x_i=2]",
            "ranks": [audit_width(n, extract=n in (8, 9)) for n in range(3, 12)],
            "limitations": ["full Catalan domain enumeration, not a fast counting algorithm",
                            "exhaustion only at the listed widths and over F2",
                            "no conclusion for higher degree, other fields, or other coordinates"]}


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("output")
    Path(parser.parse_args().output).write_text(json.dumps(audit(), indent=2) + "\n")
