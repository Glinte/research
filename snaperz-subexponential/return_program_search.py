"""Exact version-space tests for short return programs, with charged search.

A is the ordinary sweep, P sweeps only the tail, and E is exchange.
Orbit closure covers every integer power, including negative exponents.
This enumerative discovery tool is not a fast counter or a free power oracle.
"""

from itertools import product

from arithmetic_return_family import (Family, exchange, inverse_sweep,
                                      tail_power, work_ledger)
from snaperz import sweep


class SearchLimit(Exception):
    pass


class PowerOrbits:
    def __init__(self, operator, max_states=1000000):
        if operator not in ("A", "P"):
            raise ValueError("ordinary or tail sweep required")
        self.operator, self.max_states = operator, max_states
        self.locations, self.cycles = {}, []
        self.sweeps = self.gates = 0

    def info(self, state):
        state = tuple(state)
        if state not in self.locations:
            orbit, current = [], state
            while not orbit or current != state:
                if len(self.locations) + len(orbit) >= self.max_states:
                    raise SearchLimit("power-orbit state budget exhausted; no absence claim")
                orbit.append(current)
                if self.operator == "A":
                    current = sweep(current)
                    self.gates += max(0, len(state) - 1)
                else:
                    current = (current[0],) + sweep(current[1:])
                    self.gates += max(0, len(state) - 2)
                self.sweeps += 1
            number = len(self.cycles)
            self.cycles.append(tuple(orbit))
            for phase, value in enumerate(orbit):
                self.locations[value] = number, phase
        return self.locations[state]

    def power(self, state, exponent):
        number, phase = self.info(state)
        orbit = self.cycles[number]
        return orbit[(phase + exponent) % len(orbit)]

    def close(self, source):
        result = set()
        for state in source:
            if state not in result:
                number, _ = self.info(state)
                result.update(self.cycles[number])
        return result

    def statistics(self):
        return {"states": len(self.locations), "cycles": len(self.cycles),
                "sweep_evaluations": self.sweeps, "gate_evaluations": self.gates}


def sample_return(family, raw, removed, max_steps=100000):
    """Exact induced return, retaining the normalization and its real cost."""
    raw = tuple(raw)
    state = (raw[0] + removed,) + (0,) * removed + raw[1:]
    elapsed, work = 0, work_ledger()
    for step in range(1, max_steps + 1):
        state, duration = family.step(state, work)
        elapsed += duration
        if state[0] >= removed + 1 and not any(state[1:removed+1]):
            source = tail_power(raw, removed, work)
            output = tail_power((state[0] - removed,) + state[removed+1:], removed, work)
            return {"input": source, "output": output, "duration": elapsed,
                    "family_steps": step, "old_family": [family.d, family.q],
                    "removed": removed, "evaluation_work": work}
    raise SearchLimit("induced-return budget exhausted")


def root_sample(dimension):
    result = sample_return(Family(31, 435), (dimension,) + (0,)*(dimension-1), 1)
    result["physical_width"] = dimension + 17
    return result


def short_patterns(max_powers=2):
    """Application order, left to right. Exactly one E, at most k power blocks."""
    patterns = set()
    for count in range(max_powers + 1):
        for powers in product("AP", repeat=count):
            for position in range(count + 1):
                patterns.add("".join(powers[:position]) + "E" + "".join(powers[position:]))
    return sorted(patterns, key=lambda value: (len(value), value))


def topology_audit(sample, max_powers=2, max_states=1000000):
    a, p, work = PowerOrbits("A", max_states), PowerOrbits("P", max_states), work_ledger()
    levels = {"": {tuple(sample["input"])}}

    def endpoints(pattern):
        if pattern not in levels:
            before = endpoints(pattern[:-1])
            op = pattern[-1]
            levels[pattern] = ({exchange(x, work) for x in before} if op == "E"
                               else (a if op == "A" else p).close(before))
        return levels[pattern]

    records = []
    for pattern in short_patterns(max_powers):
        values = endpoints(pattern)
        records.append({"application_order": pattern, "endpoints": len(values),
                        "contains_target": tuple(sample["output"]) in values})
    return {"scope": "all integer exponents; exactly one E and at most the stated number of A/P blocks",
            "max_power_blocks": max_powers, "patterns": records,
            "A_orbits": a.statistics(), "P_orbits": p.statistics(), "exchange_work": work}


def phase_arrays(sample, bound, max_states=1000000):
    """Signatures for P^-u(y) and P^w(E(x)) in ordinary A cycles."""
    a, p, work = PowerOrbits("A", max_states), PowerOrbits("P", max_states), work_ledger()
    first, last = exchange(sample["input"], work), tuple(sample["output"])
    left, right = [], []
    for exponent in range(bound + 1):
        left.append(a.info(p.power(first, exponent)))
        right.append(a.info(p.power(last, -exponent)))
    return a, p, work, left, right


def weight_filter(sample, parameters=None):
    """Fit P^u A^(T-head-u-w) P^w E with nonnegative exponents.

    If parameters is None, enumerate the complete feasible triangle for
    this input. Otherwise filter a supplied version space of constant u,w.
    No inference from a bounded search is made beyond that explicit domain.
    """
    budget = sample["duration"] - sample["input"][0]
    if parameters is None:
        parameters = [(u, w) for u in range(budget + 1) for w in range(budget - u + 1)]
    else:
        parameters = list(parameters)
    bound = max((max(u, w) for u, w in parameters if u+w <= budget), default=0)
    a, p, work, left, right = phase_arrays(sample, bound)
    survivors = set()
    for u, w in parameters:
        if min(u, w) < 0 or u+w > budget:
            continue
        c1, i1 = left[w]
        c2, i2 = right[u]
        if c1 == c2 and (budget-u-w-(i2-i1)) % len(a.cycles[c1]) == 0:
            survivors.add((u, w))
    return survivors, {"physical_width": sample.get("physical_width"),
                       "residual_dimension": len(sample["input"]), "sweep_budget": budget,
                       "parameter_pairs_tested": len(parameters), "survivors": len(survivors),
                       "first_survivors": sorted(survivors)[:12],
                       "A_orbits": a.statistics(), "P_orbits": p.statistics(), "exchange_work": work}


def signed_representative(value, period):
    value %= period
    return value if value <= period//2 else value-period


def shortest_endpoint_program(sample, signed=False):
    """Shortest P^u A^v P^w E by ordinary gate work, with an independent clock.

    Complete P cycles cover all u,w residue classes. Ordinary A cycle
    membership determines v modulo its period. Choosing a shortest
    representative for each power proves minimality within this topology.
    Building those cycles is charged separately and can dominate execution.
    """
    a, p, work = PowerOrbits("A"), PowerOrbits("P"), work_ledger()
    start, target = exchange(sample["input"], work), tuple(sample["output"])
    start_number, _ = p.info(start)
    end_number, _ = p.info(target)
    start_orbit, end_orbit = p.cycles[start_number], p.cycles[end_number]
    # info may reuse a cycle whose stored origin is not the requested state.
    start_orbit = [p.power(start, i) for i in range(len(start_orbit))]
    end_orbit = [p.power(target, i) for i in range(len(end_orbit))]
    left = [a.info(x) for x in start_orbit]
    right = [a.info(y) for y in end_orbit]
    best, pairs = None, 0
    dimension = len(start)
    for wi, (c1, i1) in enumerate(left):
        w = signed_representative(wi, len(left)) if signed else wi
        for ui, (c2, i2) in enumerate(right):
            pairs += 1
            if c1 != c2:
                continue
            u = signed_representative(-ui, len(right)) if signed else (-ui) % len(right)
            v = signed_representative(i2-i1, len(a.cycles[c1])) if signed else (i2-i1) % len(a.cycles[c1])
            gates = (abs(u)+abs(w))*max(0, dimension-2) + abs(v)*max(0, dimension-1)
            candidate = (gates, abs(u)+abs(v)+abs(w), u, v, w)
            if best is None or candidate < best:
                best = candidate
    result = {"signed_powers": signed, "phase_pairs_tested": pairs,
              "A_orbits": a.statistics(), "P_orbits": p.statistics(), "exchange_work": work}
    if best is None:
        result["status"] = "no_endpoint_program"
        return result
    gates, calls, u, v, w = best
    assert p.power(a.power(p.power(start, w), v), u) == target
    result.update(status="shortest_endpoint_program", exponents={"u": u, "v": v, "w": w},
                  power_gate_evaluations=gates, power_sweep_calls=calls,
                  execution_gate_evaluations=gates+work["gate_evaluations"],
                  physical_duration=sample["duration"], natural_clock=sample["input"][0]+u+v+w)
    return result


def literal_program(state, u, v, w):
    """Evaluate a supplied word without orbit tables, including inverse powers."""
    work = work_ledger()
    state = exchange(state, work)
    for op, exponent in (("P", w), ("A", v), ("P", u)):
        action = sweep if exponent >= 0 else inverse_sweep
        for _ in range(abs(exponent)):
            if op == "A":
                state = action(state)
                work["full_sweeps"] += 1
                work["gate_evaluations"] += max(0, len(state)-1)
            else:
                state = (state[0],) + action(state[1:])
                work["tail_sweeps"] += 1
                work["gate_evaluations"] += max(0, len(state)-2)
    return state, work
