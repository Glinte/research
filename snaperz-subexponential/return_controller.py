"""Sharp two-width bounds for a controller with a common duration constant.

The relaxed model allows arbitrary permutations on C_m x {0,...,K-1},
root (R_m,0), and weight head+c. Constants may depend on the removed width,
but c is shared by all modes and all remaining dimensions.
"""

from math import isqrt

from arithmetic_return_family import Family, decode_canonical, sweep_power, work_ledger
from snaperz import sweep


def minimum_controller(base_period, next_period, search_cap=250000):
    """Exact minimum K if it is <=search_cap; otherwise a proved lower bound.

    A C_1 root cycle uses b modes and forces d=c+1=P/b. In C_2 let s
    states have head two and z have head one. Then Q=s*(d+1)+z*d and
    K>=max(b,s,z), with s>=1, z>=0. Every such triple is realizable in
    this relaxed two-width model by cycling those states and fixing the rest.
    """
    if any(type(v) is not int for v in (base_period, next_period, search_cap)):
        raise ValueError("integer periods and search cap required")
    if base_period < 1 or next_period < 2 or search_cap < 1:
        raise ValueError("P>=1, Q>=2 and positive search cap required")
    best = None
    tested, divisors = 0, 0
    for b in range(1, min(base_period, search_cap) + 1):
        if best is not None and b >= best["controller_states"]:
            break
        tested += 1
        if base_period % b:
            continue
        divisors += 1
        d = base_period // b
        # Put r=s+z. The constraints 1<=s<=r give this interval for r.
        low, high = (next_period + d) // (d + 1), (next_period - 1) // d
        if low > high:
            continue
        # max(s,z)=max(Q-r*d, r*(d+1)-Q) is convex. Its real minimum
        # is at 2Q/(2d+1); inspect the two nearest feasible integers.
        crossing = 2 * next_period // (2 * d + 1)
        for r in sorted({max(low, min(high, crossing)),
                         max(low, min(high, crossing + 1))}):
            s = next_period - r * d
            z = r - s
            k = max(b, s, z)
            if k <= search_cap and (best is None or k < best["controller_states"]):
                best = {"controller_states": k, "constant": d - 1,
                        "base_cycle_modes": b, "head_two_states": s,
                        "head_one_states": z}
    result = {"base_period": base_period, "next_period": next_period,
              "search_cap": search_cap, "b_values_tested": tested,
              "divisors_tested": divisors,
              "scope": "two-width relaxed model only; no physical return map constructed"}
    if best is None:
        result.update(status="no_model_within_cap", lower_bound=search_cap + 1)
    else:
        result.update(status="exact_two_width_minimum", witness=best)
    return result


def verify_controller_witness(base_period, next_period, witness):
    """Check a succinct explicit cycle construction without expanding K states."""
    k, c = witness["controller_states"], witness["constant"]
    b, s, z = (witness[key] for key in
               ("base_cycle_modes", "head_two_states", "head_one_states"))
    return (all(type(v) is int for v in (k, c, b, s, z)) and c >= 0 and
            1 <= b <= k and 1 <= s <= k and 0 <= z <= k and
            b * (c + 1) == base_period and
            s * (c + 2) + z * (c + 1) == next_period)


def prime_certificate(value):
    """Elementary trial-division certificate for the small audited primes."""
    if type(value) is not int or value < 2:
        raise ValueError("integer>=2 required")
    for divisor in range(2, isqrt(value) + 1):
        if value % divisor == 0:
            return {"value": value, "prime": False, "factor": divisor}
    return {"value": value, "prime": True, "checked_through": isqrt(value)}


def two_mode_fit(base_period, next_period):
    """Fit supplied P,Q when the duration constant may depend on the mode.

    Cycles contain (head,mode) pairs; unlisted states are fixed. Both roots
    use mode zero. This demonstrates a limitation of the obstruction,
    not a method for discovering the physical periods or a decoder.
    """
    if (type(base_period) is not int or type(next_period) is not int or
            base_period < 1 or next_period < 2):
        raise ValueError("integer P>=1 and Q>=2 required")
    if next_period <= base_period:
        constants = (next_period - 2, base_period - next_period)
        first, second = ((1, 0), (1, 1)), ((2, 0),)
    elif next_period == base_period + 1:
        constants = (base_period - 1, 0)
        first, second = ((1, 0),), ((2, 0),)
    else:
        constants = (base_period - 1, next_period - base_period - 2)
        first, second = ((1, 0),), ((2, 0), (1, 1))
    return {"mode_constants": constants, "base_root_cycle": first,
            "next_root_cycle": second}


def two_section_witness():
    """A canonical failure of duration depending only on mode and reduced head.

    In F_(31,435), U0={(a+1,0,z)} and U1={(1,x)} are disjoint copies
    of C_m. The C_7 root lap exits their union, and the induced U1
    excursions at identical reduced head one have different durations.
    """
    family = Family(31, 435)
    family_work = work_ledger()
    root = (7, 0, 0, 0, 0, 0, 0)
    current, elapsed, trace = root, 0, []
    for step in range(4):
        if current[0] >= 2 and current[1] == 0:
            mode, reduced = 0, (current[0] - 1,) + current[2:]
        elif current[0] == 1:
            mode, reduced = 1, current[1:]
        else:
            mode, reduced = None, None
        trace.append({"family_step": step, "physical_time": elapsed,
                      "state": current, "mode": mode, "reduced_state": reduced})
        current, duration = family.step(current, family_work)
        elapsed += duration
    assert current == root and elapsed == 1875
    trace.append({"family_step": 4, "physical_time": elapsed,
                  "state": current, "mode": 0,
                  "reduced_state": (6, 0, 0, 0, 0, 0)})

    # Independent literal physical replay also detects every 16-zero visit.
    physical = (23,) + (0,) * 22
    visits = []
    for time in range(elapsed + 1):
        if physical[0] >= 17 and not any(physical[1:17]):
            normalized = ((physical[0] - 16,) +
                          sweep_power(physical[17:], 15))
            visits.append((time, normalized))
        if time < elapsed:
            physical = sweep(physical)
    assert visits == [(row["physical_time"], row["state"]) for row in trace]
    assert physical == decode_canonical(root, 16, family_work)
    returns = [row for row in trace if row["mode"] is not None]
    excursions = [{"mode": first["mode"], "reduced_state": first["reduced_state"],
                   "duration": second["physical_time"] - first["physical_time"]}
                  for first, second in zip(returns, returns[1:])]
    assert excursions[1]["mode"] == excursions[2]["mode"] == 1
    assert excursions[1]["reduced_state"][0] == excursions[2]["reduced_state"][0] == 1
    assert (excursions[1]["duration"], excursions[2]["duration"]) == (935, 467)
    return {"physical_width": 23, "reduced_dimension": 6, "period": elapsed,
            "trace": trace, "induced_excursions": excursions,
            "family_work": family_work,
            "independent_physical_sweeps": elapsed,
            "normalizing_tail_sweeps": 15 * len(visits)}
