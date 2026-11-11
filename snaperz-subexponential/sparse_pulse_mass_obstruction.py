"""Exact mass-sensitive necessary bounds for sparse modular state descriptions.

The universal bound concerns a consecutive interval of DISTINCT rows. The
profile bound also bounds the number of distinct rows in an arbitrary supplied
interval. Neither function certifies Snaperz gate consistency or a pulse count.
"""

from math import lcm

from modular_pulse_filters import Pulse, progression_count


def mass_ball_capacities(width, maximum_radius=None):
    if type(width) is not int or width < 1:
        raise ValueError("positive integer width/mass required")
    maximum_radius = width if maximum_radius is None else maximum_radius
    if type(maximum_radius) is not int or not 0 <= maximum_radius <= width:
        raise ValueError("radius must be an integer between zero and width")
    choose_positions = choose_mass = total = 1
    values = [1]
    for radius in range(1, maximum_radius+1):
        choose_positions = choose_positions*(width-radius+1)//radius
        choose_mass = choose_mass*(width+radius)//radius
        total += choose_positions*choose_mass
        values.append(total)
    return tuple(values)


def uniform_piece_bound(width, coordinate_pulse_occurrences, threshold,
                        max_threshold=100000, max_radius_terms=10000):
    """Uniform length bound for an injective interval, independent of moduli."""
    if (type(width) is not int or width < 1 or type(coordinate_pulse_occurrences) is not int
            or coordinate_pulse_occurrences < 0 or type(threshold) is not int or threshold < 1
            or any(type(cap) is not int or cap < 1 for cap in (max_threshold, max_radius_terms))):
        raise ValueError("integer dimensions, pulse count, threshold, and positive budgets required")
    K, B = coordinate_pulse_occurrences, threshold
    if K == 0:
        return {"status": "complete", "width": width, "coordinate_pulse_occurrences": 0,
                "threshold": B, "radius": 0, "injective_interval_length_upper_bound": 1,
                "bound_bits": 1, "work": {"lcm_merges": 0, "mass_ball_terms": 0}}
    radius = min(width, (4*K+B-1)//B)
    if B > max_threshold or radius > max_radius_terms:
        return {"status": "inconclusive", "reason": "uniform_bound_budget",
                "threshold": B, "radius": radius}
    period = 1
    for modulus in range(2, B+1):
        period = lcm(period, modulus)
    capacity = mass_ball_capacities(width, radius)[-1]
    bound = max(B, 2*period*capacity)
    return {"status": "complete", "width": width, "coordinate_pulse_occurrences": K,
            "threshold": B, "radius": radius, "universal_small_clock_period": period,
            "mass_ball_capacity": capacity, "injective_interval_length_upper_bound": bound,
            "bound_bits": bound.bit_length(),
            "work": {"lcm_merges": max(0, B-1), "mass_ball_terms": radius}}


def profile_capacity_filter(width, pulses_by_coordinate, start, stop,
                            max_width=4096, max_work=5000000):
    """Reject feature sets that cannot distinguish all times with mass <= width.

    Decoder functions are granted arbitrarily. A not_excluded result does not
    establish injectivity, mass validity, or dynamical consistency.
    """
    if (type(width) is not int or width < 1 or type(start) is not int or type(stop) is not int
            or start > stop or any(type(cap) is not int or cap < 1 for cap in (max_width, max_work))):
        raise ValueError("integer width/interval and positive budgets required")
    if width > max_width:
        return {"status": "inconclusive", "reason": "profile_width_budget"}
    if len(pulses_by_coordinate) != width:
        raise ValueError("one pulse collection per coordinate required")
    profiles, inputs = [], 0
    for row in pulses_by_coordinate:
        if any(not isinstance(pulse, Pulse) for pulse in row):
            raise ValueError("Pulse objects required")
        inputs += len(row)
        if inputs > max_work:
            return {"status": "inconclusive", "reason": "profile_work_budget"}
        profiles.append(set(row))
    occurrences = sum(map(len, profiles))
    moduli = sorted({pulse.modulus for row in profiles for pulse in row})
    planned_work = inputs+occurrences+width+len(moduli)+(len(moduli)+1)*(width+1)
    if planned_work > max_work:
        return {"status": "inconclusive", "reason": "profile_work_budget",
                "planned_work_units": planned_work}
    incidences = {modulus: 0 for modulus in moduli}
    for row in profiles:
        for pulse in row:
            incidences[pulse.modulus] += progression_count(pulse, start, stop)
    rare = sum(incidences.values())
    balls = mass_ball_capacities(width)
    period, best, trials = 1, None, 0
    for threshold in (0, *moduli):
        if threshold:
            period = lcm(period, threshold)
            rare -= incidences[threshold]
        for radius, ball in enumerate(balls):
            trials += 1
            near, far = period*ball, rare//(radius+1)
            bound = near+far
            if best is None or bound < best["distinct_rows_upper_bound"]:
                best = {"threshold": threshold, "radius": radius, "small_clock_period": period,
                        "rare_coordinate_time_incidences": rare, "mass_ball_capacity": ball,
                        "near_reference_capacity": near, "far_time_bound": far,
                        "distinct_rows_upper_bound": bound}
    return {"status": "excluded" if best["distinct_rows_upper_bound"] < stop-start else "not_excluded",
            "width": width, "interval": (start, stop), "interval_length": stop-start,
            "coordinate_pulse_occurrences": occurrences, **best,
            "assumption": "all rows are nonnegative integer vectors of total mass at most width",
            "work": {"input_pulse_occurrences": inputs, "progression_counts": occurrences,
                     "mass_ball_terms": width, "lcm_merges": len(moduli),
                     "thresholds_evaluated": len(moduli)+1, "radius_bounds_evaluated": trials,
                     "time_positions_enumerated": 0}}


def one_hot_clock_profiles(moduli):
    """Catalan pair encoding of every residue of each clock; no orbit claim.

    Each pulse bit b contributes (2-b,b), so mass equals width. The complete
    state determines every clock residue and is injective for one lcm period.
    """
    moduli = tuple(moduli)
    if not moduli or any(type(m) is not int or m < 1 for m in moduli):
        raise ValueError("nonempty positive integer clock list required")
    profiles = tuple((Pulse(modulus, residue),) for modulus in moduli
                     for residue in range(modulus) for _ in range(2))
    period = 1
    for modulus in moduli:
        period = lcm(period, modulus)
    return profiles, period


def one_hot_clock_row(profiles, time):
    return tuple((2-profile[0].at(time)) if i % 2 == 0 else profile[0].at(time)
                 for i, profile in enumerate(profiles))
