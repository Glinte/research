"""A total-clock obstruction to straight-line weighted return programs.

Every A/P/E word acts by a permutation of C_m. Summing its signed clock
over that entire domain gives an additive homomorphism. This module
checks that invariant against literal physical zero-prefix returns.
"""

from math import gcd

from arithmetic_return_family import (CANONICAL_FAMILIES, Family, inverse_sweep,
                                      tail_power, work_ledger)
from snaperz import catalan_number, states, sweep


def clock_lattice(dimension):
    if type(dimension) is not int or dimension < 1:
        raise ValueError("a positive integer dimension is required")
    size = catalan_number(dimension)
    head_sum = catalan_number(dimension + 1) - size
    return {"dimension": dimension, "domain_size": size, "head_sum": head_sum,
            "clock_gcd": gcd(size, head_sum)}


def word_total_clock(word, dimension):
    lattice = clock_lattice(dimension)
    ordinary = sum(op.exponent for op in word if op.name in ("A", "P"))
    exchanges = sum(op.exponent for op in word if op.name == "E")
    return ordinary * lattice["domain_size"] + exchanges * lattice["head_sum"]


def _inverse_tail(state, exponent):
    tail = tuple(state[1:])
    if len(tail) > 1:
        for _ in range(exponent):
            tail = inverse_sweep(tail)
    return (state[0],) + tail


def physical_section_return(reduced, removed, max_sweeps=100000, visited=None):
    """Literal first return of A to D_R(C_m), including exact normalization.

    D_R(a,z)=(a+R,0^R,A_tail^(-(R-1))z). Optional visited is a shared set
    used to check that the return towers from different section states
    are disjoint. Budgets return an incomplete result, never a clock.
    """
    reduced = tuple(reduced)
    if (not reduced or any(type(v) is not int or v < 1
                           for v in (removed, max_sweeps))):
        raise ValueError("a state and positive section/budget are required")
    shifted = _inverse_tail(reduced, removed - 1)
    initial = (reduced[0] + removed,) + (0,) * removed + shifted[1:]
    current = initial
    width = len(initial)
    for elapsed in range(1, max_sweeps + 1):
        if visited is not None:
            if current in visited:
                raise AssertionError("physical return towers overlap")
            visited.add(current)
        current = sweep(current)
        if current[0] > removed and not any(current[1:removed + 1]):
            raw = (current[0] - removed,) + current[removed + 1:]
            target = tail_power(raw, removed - 1)
            normalization_gates = 2 * (removed - 1) * max(0, len(reduced) - 2)
            return {"status": "complete", "input": reduced, "output": target,
                    "duration": elapsed, "physical_sweeps": elapsed,
                    "physical_gate_evaluations": elapsed * (width - 1),
                    "normalization_gate_evaluations": normalization_gates}
    return {"status": "sweep_limit", "input": reduced, "physical_sweeps": max_sweeps,
            "physical_gate_evaluations": max_sweeps * (width - 1),
            "normalization_gate_evaluations": (removed - 1) * max(0, len(reduced) - 2)}


def family_section_return(reduced, removed, max_steps=100000):
    """Independent return computation from the largest certified seed."""
    seeds = {1: Family(1, 0), **CANONICAL_FAMILIES}
    base = max(r for r in seeds if r <= removed)
    extra = removed - base
    shifted = _inverse_tail(reduced, extra)
    current = (reduced[0] + extra,) + (0,) * extra + shifted[1:]
    work = work_ledger()
    work["gate_evaluations"] += extra * max(0, len(reduced) - 2)
    elapsed = 0
    for _ in range(max_steps):
        current, duration = seeds[base].step(current, work)
        elapsed += duration
        if current[0] > extra and not any(current[1:extra + 1]):
            raw = (current[0] - extra,) + current[extra + 1:]
            target = tail_power(raw, extra, work)
            return {"status": "complete", "output": target, "duration": elapsed,
                    "seed_removed": base, "statistics": work}
    return {"status": "step_limit", "seed_removed": base, "statistics": work}


def section_certificate(removed, dimension, max_sweeps=100000, verify_saturation=False):
    lattice = clock_lattice(dimension)
    domain = list(states(dimension))
    transitions = []
    visited = set() if verify_saturation else None
    for state in domain:
        direct = physical_section_return(state, removed, max_sweeps, visited)
        if direct["status"] != "complete":
            return {**lattice, "removed": removed, "status": "incomplete",
                    "completed_states": len(transitions), "failure": direct,
                    "physical_sweeps": sum(r["physical_sweeps"] for r in transitions)
                                       + direct["physical_sweeps"],
                    "physical_gate_evaluations": sum(r["physical_gate_evaluations"] for r in transitions)
                                                + direct["physical_gate_evaluations"],
                    "normalization_gate_evaluations": sum(r["normalization_gate_evaluations"] for r in transitions)
                                                     + direct["normalization_gate_evaluations"],
                    "family_gate_evaluations": sum(r["family_gate_evaluations"] for r in transitions)}
        reference = family_section_return(state, removed, max_steps=max_sweeps)
        assert reference["status"] == "complete"
        assert (reference["output"], reference["duration"]) == (direct["output"], direct["duration"])
        direct["family_seed"] = reference["seed_removed"]
        direct["family_gate_evaluations"] = reference["statistics"]["gate_evaluations"]
        direct["family_steps"] = reference["statistics"]["family_steps"]
        transitions.append(direct)
    assert {r["output"] for r in transitions} == set(domain)
    total = sum(r["duration"] for r in transitions)
    if visited is not None:
        assert len(visited) == total
    residue = total % lattice["clock_gcd"]
    return {**lattice, "removed": removed, "physical_width": dimension + removed,
            "status": "rejected_by_clock_lattice" if residue else "passes_necessary_condition",
            "total_clock": total, "clock_residue": residue,
            "saturation_states_explicitly_checked": len(visited) if visited is not None else None,
            "physical_sweeps": total,
            "physical_gate_evaluations": sum(r["physical_gate_evaluations"] for r in transitions),
            "normalization_gate_evaluations": sum(r["normalization_gate_evaluations"] for r in transitions),
            "family_gate_evaluations": sum(r["family_gate_evaluations"] for r in transitions),
            "transitions": transitions}
