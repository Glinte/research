"""Paid finite audit of the controlled peak and particle representations."""

import hashlib
import itertools
import json
from pathlib import Path

from controlled_peak import (
    delete, lift, lifted_step, occupancies, particle_step, positions,
    run_controls,
)
from mass_prefix import partial_sweep, project
from snaperz import states, sweep


def finite_audit(max_width=10):
    rows = []
    for n in range(1, max_width + 1):
        count = 0
        for state in states(n):
            particles = positions(state)
            assert occupancies(particles) == state
            for stopped, operation in ((False, sweep), (True, partial_sweep)):
                following = operation(state)
                assert occupancies(particle_step(particles, stopped)) == following
                if n > 1:
                    base, fibre = delete(state)
                    assert lift(base, fibre) == state
                    assert lift(*lifted_step(base, fibre, stopped)) == following
            if n > 1:
                assert project(sweep(state), n - 1) == project(partial_sweep(state), n - 1)
            count += 1
        rows.append({"width": n, "states": count, "particle_checks": 2 * count,
                     "fibre_checks": 2 * count if n > 1 else 0})
    return rows


def controlled_audit(max_width=6, length=4):
    count = 0
    for n in range(1, max_width + 1):
        for state in states(n):
            for word in itertools.product((False, True), repeat=length):
                following, parity = state, 0
                for stopped in word:
                    parity ^= following[-1]
                    following = (partial_sweep if stopped else sweep)(following)
                assert run_controls(positions(state), word) == (positions(following), length, parity)
                count += 1
    return {"max_width": max_width, "word_length": length, "words_checked": count,
            "physical_sweeps": length * count, "particle_sweeps": length * count}


def canonical_audit(n, step_budget=200000):
    root = (n,) + (0,) * (n - 1)
    state, particles, visits = root, positions(root), 0
    for elapsed in range(1, step_budget + 1):
        assert state[-1] == int(particles[-1] == n - 1)
        visits += state[-1]
        state, particles = sweep(state), particle_step(particles)
        assert occupancies(particles) == state
        if state == root:
            return {"status": "complete_literal_comparison", "width": n,
                    "period": elapsed, "terminal_visits": visits,
                    "epsilon": visits % 2, "pulses": (1 + visits % 2) * elapsed - n + 1,
                    "physical_sweeps": elapsed, "particle_sweeps": elapsed,
                    "physical_gate_evaluations": (n - 1) * elapsed,
                    "particle_carrier_evaluations": (n - 1) * elapsed}
    return {"status": "step_budget", "width": n, "step_budget": step_budget,
            "physical_sweeps": step_budget, "particle_sweeps": step_budget}


def main():
    sources = ("controlled_peak.py", "controlled_peak_audit.py", "test_controlled_peak.py",
               "controlled-peak-recursion.md", "snaperz.py", "mass_prefix.py",
               "even_peak_contraction.py")
    here = Path(__file__).resolve().parent
    result = {
        "scope": "exact one-step representation; no long-time acceleration claimed",
        "source_sha256": {name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
        "finite_states": finite_audit(),
        "controlled_words": controlled_audit(),
        "canonical_controls": [canonical_audit(n) for n in (16, 21, 31)],
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
