"""Independent finite gate checks and unbounded arithmetic certificates."""

from collections import Counter
import hashlib
import json
from math import gcd
from pathlib import Path

from bounded_four_wave import wave_state
from orbit_gcd_relation import answer, block, horizontal_witness, membership, pair, period


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def literal(state, work):
    a = list(state)
    for i in range(len(a) - 1):
        left, right = a[i:i + 2]
        if left == 1:
            a[i], a[i + 1] = right + 1, 0
        elif left >= 2:
            a[i], a[i + 1] = left - 1, right + 1
    work["ordinary_sweeps"] += 1
    work["local_gates"] += len(a) - 1
    return tuple(a)


def catalan(state):
    height = 0
    for a in state:
        height += a - 1
        if height < 0:
            return False
    return height == 0


def cycle(source, cap, work):
    at, current = {}, source
    for time in range(cap):
        require(current not in at, "unexpected repeat before the source")
        require(catalan(current), "Catalan domain throughout")
        require(current[-1] == 0 and max(current) <= 4, "silence and cap four")
        at[current] = time
        current = literal(current, work)
        if current == source:
            return at
    raise AssertionError("explicit cycle cap exhausted")


def check_witness(d, lower):
    w = horizontal_witness(d, lower)
    r, s, q = w["r"], w["s"], w["common_factor"]
    require(r >= lower and s == 49*d, "fixed slice and arbitrary threshold")
    require(w["rejected_periods"] == (9*r+7, 9*s+7), "rejected periods")
    require(w["accepted_periods"] == (9*(r+d)+7, 9*s+7), "accepted periods")
    require((9*r+7) % q == 0 and 9*s+7 == 7*q, "common factor")
    require(gcd(9*d, q) == 1 and (9*(r+d)+7) % 7 == 1, "coprimality proof")
    require(gcd(*w["rejected_periods"]) > 1, "rejected membership")
    require(gcd(*w["accepted_periods"]) == 1, "accepted membership")
    return w


def audit():
    validation, construction = Counter(), Counter()
    for r in range(49):
        source = block(r)
        require(source == wave_state(len(source)), "existing wave identification")
        require(block(r, 1) == literal(source, validation), "explicit next phase")
        orbit = cycle(source, period(r), validation)
        require(len(orbit) == period(r), "primitive single-wave period")
        validation["single_wave_cycles"] += 1

    targets = {(r, s): pair(r, s)[1] for r in range(9) for s in range(9)}
    hits = 0
    for r in range(9):
        for s in range(9):
            source, target = pair(r, s)
            predicted = answer(r, s)
            construction["compact_arithmetic_queries"] += 1
            orbit = cycle(source, predicted["primitive_period"], validation)
            require(len(orbit) == predicted["primitive_period"], "product period")
            require(predicted["first_hit"] == orbit.get(target), "least hitting time")
            require(predicted["same_orbit"] == (target in orbit), "coprimality membership")
            require(predicted["literal_sweeps"] == 0, "no constructor replay")
            hits += predicted["same_orbit"]
            for candidate in targets.values():
                parsed = membership(source, candidate)
                require(parsed["same_orbit"] == (candidate in orbit), "full parsed family")
                require(parsed["first_hit"] == orbit.get(candidate), "parsed first clock")
                construction["explicit_word_queries"] += 1
            validation["product_cycles"] += 1

    for d in range(1, 10001):
        check_witness(d, 10**9)
    huge = []
    for d, lower in ((1, 1 << 4096), ((1 << 2048)+31, 1 << 4096),
                     (10**1000, 10**2000)):
        w = check_witness(d, lower)
        huge.append(dict(period_bits=d.bit_length(), threshold_bits=lower.bit_length(),
                         r_bits=w["r"].bit_length(), s_bits=w["s"].bit_length(),
                         materialized_words=False))

    binary_queries = []
    for r, s in (((1 << 2048)+13, (1 << 2047)+17), (10**1000, 10**1000),
                 (10**1000, 10**1000+1)):
        result = answer(r, s)
        p, q = result["component_periods"]
        if result["same_orbit"]:
            t = result["first_hit"]
            require(0 < t < p*q and t % p == 0 and t % q == 1, "huge CRT clock")
        else:
            require(gcd(p, q) > 1 and result["first_hit"] is None, "huge nonmembership")
        binary_queries.append(dict(r_bits=r.bit_length(), s_bits=s.bit_length(),
                                   same_orbit=result["same_orbit"],
                                   first_hit_bits=(result["first_hit"].bit_length()
                                                   if result["same_orbit"] else None),
                                   literal_sweeps=result["literal_sweeps"]))

    directory = Path(__file__).resolve().parent
    files = ("orbit_gcd_relation.py", "orbit_gcd_audit.py", "test_orbit_gcd_relation.py",
             "bounded_four_wave.py", "bounded_three.py")
    return dict(
        source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                       for name in files},
        caps=dict(single_wave_parameter=48, product_parameters=8,
                  cycle_cap="proved primitive period", horizontal_periods=10000),
        independent_validation_work=dict(validation), construction_work=dict(construction),
        accepted_aligned_products=hits, horizontal_certificates=10003,
        large_horizontal_certificates=huge, binary_membership_queries=binary_queries,
        scope="Uniform nonrationality on a noncanonical wave family with easy arithmetic queries.",
        limitations=[
            "Finite tests do not prove nonsemilinearity; the arbitrary-D construction does.",
            "No lower bound on width-dependent automaton size is asserted.",
            "No canonical membership or subexponential counting theorem follows.",
        ],
    )


if __name__ == "__main__":
    report = audit()
    target = Path(__file__).resolve().parent / "results/orbit-relation-nonrational.json"
    target.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in
                      ("independent_validation_work", "construction_work",
                       "accepted_aligned_products", "binary_membership_queries")}, indent=2))
