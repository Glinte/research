"""Necessary canonical period signatures for uniform weighted reductions.

The broad model permits ANY permutation of C_m fixing the choice of root,
with step weight x[0] + c_R and c_R independent of the remaining width m.
A surviving signature is not a return-map certificate or a fast counter.
"""

from snaperz import catalan_number
from return_family_table import table_count


def period_candidates(width, pulses):
    """Keep both midpoint interpretations allowed by T=(1+epsilon)p-n+1.

    epsilon=1 requires an even p. Also use the proved elementary p>=n+1
    for n>=3. No midpoint value is inferred from the pulse table.
    """
    if type(width) is not int or type(pulses) is not int or min(width, pulses) < 1:
        raise ValueError("positive integer width and pulse count required")
    total = pulses + width - 1
    candidates = {total}
    if total % 4 == 0:
        candidates.add(total // 2)
    return tuple(sorted(p for p in candidates if width < 3 or p >= width + 1))


def cycle_length_interval(base_period, target_period, dimension):
    """Possible root-cycle sizes under the necessary head-sum bounds.

    base_period=p_(R+1) forces c_R=base_period-1. For a cycle of r
    distinct Catalan states containing the root, the target period obeys
      r*base_period + m-1 <= target <= r*(base_period+m-2) + 1.
    The returned inclusive interval is a relaxation, not realizability.
    """
    if any(type(v) is not int for v in (base_period, target_period, dimension)):
        raise ValueError("integer parameters required")
    if min(base_period, target_period) < 1 or dimension < 2:
        raise ValueError("positive periods and dimension>=2 required")
    denominator = base_period + dimension - 2
    low = max(1, (target_period - 1 + denominator - 1) // denominator)
    high = min(catalan_number(dimension),
               (target_period - dimension + 1) // base_period)
    return (low, high) if low <= high else None


def sieve(removed, periods, max_dimension=8):
    """Reject a removed width using sets of possible physical periods.

    Missing widths are skipped. Uncertainty is preserved independently at
    each width, making rejection sound even without known midpoint bits.
    """
    if type(removed) is not int or removed < 1 or max_dimension < 2:
        raise ValueError("positive removed width and dimension budget>=2 required")
    initial = sorted(set(periods.get(removed + 1, ())))
    survivors, checks, comparisons = initial[:], [], 0
    if initial:
        for dimension in range(2, max_dimension + 1):
            targets = sorted(set(periods.get(removed + dimension, ())))
            if not targets:
                continue
            rejected, remaining = [], []
            for base in survivors:
                compatible = []
                for target in targets:
                    comparisons += 1
                    interval = cycle_length_interval(base, target, dimension)
                    if interval is not None:
                        compatible.append({"target_period": target, "cycle_lengths": interval})
                if compatible:
                    remaining.append(base)
                else:
                    rejected.append(base)
            survivors = remaining
            checks.append({"dimension": dimension, "target_periods": targets,
                           "rejected_base_periods": rejected,
                           "surviving_base_periods": survivors[:]})
            if not survivors:
                break
    status = ("insufficient_data" if not checks else
              "compatible_necessary_conditions" if survivors else "rejected_by_periods")
    return {"removed": removed, "status": status, "base_period_candidates": initial,
            "surviving_base_periods": survivors, "checks": checks,
            "integer_comparisons": comparisons, "orbit_sweeps": 0}


def family_parameter_sieve(removed, periods, max_dimension=8, max_parameters=10000):
    """Test every nonnegative (d,q) using exact small canonical periods.

    The singleton forces d+q=p_(R+1)-1. Tables cost C_m states per
    evaluation; all that work is reported. No claim is made beyond the
    supplied widths, and matching weighted periods does not certify a map.
    """
    if removed < 1 or max_dimension < 2 or max_parameters < 1:
        raise ValueError("positive budgets and removed width required")
    if removed + 1 not in periods:
        return {"removed": removed, "status": "insufficient_data"}
    base = periods[removed + 1]
    if base > max_parameters:
        return {"removed": removed, "status": "parameter_budget",
                "parameters_required": base, "parameter_budget": max_parameters}
    candidates = [(base - 1 - q, q) for q in range(base)]
    work = {"table_evaluations": 0, "states_constructed": 0,
            "transition_gate_evaluations": 0, "permutation_entry_updates": 0,
            "family_states_visited": 0}
    stages = []
    for dimension in range(2, max_dimension + 1):
        if removed + dimension not in periods:
            continue
        following = []
        for d, q in candidates:
            result = table_count(dimension, d, q)
            if result["status"] != "exact_family_cycle":
                return {"removed": removed, "status": "table_budget",
                        "dimension": dimension, "work": work}
            work["table_evaluations"] += 1
            for key in work.keys() - {"table_evaluations"}:
                work[key] += result["statistics"][key]
            if result["weighted_root_period"] == periods[removed + dimension]:
                following.append((d, q))
        candidates = following
        stages.append({"dimension": dimension, "target_period": periods[removed + dimension],
                       "surviving_parameters": candidates[:]})
        if not candidates:
            break
    return {"removed": removed, "status": "compatible_necessary_conditions" if candidates
            else "rejected_by_periods", "constant": base - 1,
            "initial_parameters": base, "surviving_parameters": candidates,
            "stages": stages, "work": work}
