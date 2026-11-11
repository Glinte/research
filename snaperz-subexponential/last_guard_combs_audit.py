"""Bounded independent gate replays for the one-guard comb theorem."""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from last_guard_combs import classify, evaluate, seed, step
from snaperz import states


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def literal(state, work=None, *, snaperz=False):
    """Local gates, independent of the production contour implementation."""
    a = list(state)
    prefix = 0
    for i in range(len(a) - 1):
        left, right = a[i:i + 2]
        if snaperz or i == len(a) - 2:
            if left == 1:
                a[i], a[i + 1] = right + 1, 0
            elif left >= 2:
                a[i], a[i + 1] = left - 1, right + 1
        else:
            floor = max(0, i + 1 - prefix)
            a[i] = left - 1 if left > floor else left + right
            a[i + 1] = left + right - a[i]
        prefix += a[i]
    if work is not None:
        kind = "snaperz" if snaperz else "one_guard"
        work[kind + "_sweeps"] += 1
        work[kind + "_gates"] += len(a) - 1
    return tuple(a)


def cycle(source, cap, work=None):
    """Return a primitive literal orbit, failing explicitly at the cap."""
    orbit, seen, current = [], set(), source
    for _ in range(cap):
        require(current not in seen, "unexpected repeat before the source")
        orbit.append(current)
        seen.add(current)
        current = literal(current, work)
        if current == source:
            return orbit
    raise AssertionError("literal cycle exceeded its explicit cap")


def check_query(orbit, phase, time, construction):
    period = len(orbit)
    work = Counter()
    answer = evaluate(orbit[phase], time, work)
    require(answer["status"] == "complete", "certified query accepted")
    require(answer["endpoint"] == orbit[(phase + time) % period], "query endpoint")
    laps, rest = divmod(time, period)
    visits = laps * sum(x[-1] for x in orbit)
    visits += sum(orbit[(phase + j) % period][-1] for j in range(rest))
    require(answer["terminal_visits"] == visits, "independent query count")
    require(answer["terminal_parity"] == visits % 2, "query parity")
    require(answer["orbit"]["source"] == orbit[0], "query binary source")
    require(answer["orbit"]["phase"] == phase, "query phase")
    require(work["modified_sweeps"] <= 4 * len(orbit[0]) - 4, "query work bound")
    construction.update(work)
    return dict(width=len(orbit[0]), phase=phase, time_bits=time.bit_length(),
                count_bits=visits.bit_length(), modified_sweeps=work["modified_sweeps"])


def canonical_escape(work=None):
    source = (6, 0, 0, 0, 0, 0)
    path = [source]
    for _ in range(6):
        path.append(literal(path[-1], work, snaperz=True))
    require(path[-1] == (2, 0, 2, 0, 2, 0), "width-six canonical state")
    require(all(classify(x) is not None for x in path[:-1]), "earlier phases covered")
    require(classify(path[-1]) is None, "first canonical escape")
    escaped = cycle(path[-1], 22, work)
    require(len(escaped) == 22, "escaped one-guard period")
    return dict(width=6, time=6, state=path[-1], one_guard_period=len(escaped),
                family_period=11)


def audit():
    validation, membership, queries = Counter(), Counter(), Counter()
    family_rows, domain_rows, large_queries = [], [], []
    small_unions = {}
    huge_time = (1 << 1000) + 37
    for n in range(3, 13):
        union = {}
        for bits in product((0, 1), repeat=n - 3):
            source = seed(bits)
            orbit = cycle(source, 2 * n - 1, validation)
            require(len(orbit) == 2 * n - 1, "primitive family period")
            expected = [0, 0] + [1] * (source[0] - 1) + [0] * (2*n - source[0] - 2)
            require([x[-1] for x in orbit] == expected, "whole terminal history")
            for phase, x in enumerate(orbit):
                require(x not in union, "binary sources give distinct cycles")
                union[x] = (source, phase)
            check_query(orbit, (sum(bits) + 1) % len(orbit), huge_time, queries)
            validation["source_cycles"] += 1
        require(len(union) == (2*n - 1) * 2**(n - 3), "family census")
        family_rows.append(dict(width=n, cycles=2**(n - 3), states=len(union)))
        if n <= 9:
            small_unions[n] = union

    for n in range(1, 10):
        total, accepted = 0, 0
        for x in states(n):
            require(step(x) == literal(x, validation), "contour equals local gates")
            if n >= 3:
                work = Counter()
                answer = classify(x, work)
                expected = small_unions[n].get(x)
                require((answer is None) == (expected is None), "whole-domain membership")
                if expected is not None:
                    accepted += 1
                    require((answer["source"], answer["phase"]) == expected,
                            "whole-domain orbit address")
                require(work["modified_sweeps"] <= 2*n - 2, "membership work bound")
                membership.update(work)
            total += 1
        domain_rows.append(dict(width=n, states=total, family_states=accepted))

    for n in (64, 257, 1000):
        bits = tuple(int((i*i + 3*i) % 7 < 3) for i in range(n - 3))
        orbit = cycle(seed(bits), 2*n - 1, validation)
        require(len(orbit) == 2*n - 1, "larger primitive period")
        large_queries.append(check_query(orbit, 37, huge_time, queries))

    escape = canonical_escape(validation)
    directory = Path(__file__).resolve().parent
    files = ("last_guard_combs.py", "last_guard_combs_audit.py",
             "test_last_guard_combs.py", "snaperz.py")
    return dict(
        source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest()
                       for name in files},
        caps=dict(binary_source_width=12, full_catalan_width=9,
                  larger_widths=[64, 257, 1000], family_cycle_sweeps="2n-1",
                  escaped_cycle_sweeps=22),
        families=family_rows, full_domains=domain_rows, large_queries=large_queries,
        canonical_escape=escape, independent_validation_work=dict(validation),
        membership_construction_work=dict(membership), query_construction_work=dict(queries),
        scope="Finite checks of the all-width comb proof for Q_n, not A_n.",
        limitations=[
            "The family need not contain every Q_n cycle of period 2n-1.",
            "Canonical Snaperz coverage fails at width six, time six.",
            "No recursive reduction of canonical Snaperz counting is established.",
            "Sweep ledgers are operation counts, not measured bit-operation counts.",
        ],
    )


if __name__ == "__main__":
    report = audit()
    target = Path(__file__).resolve().parent / "results/last-guard-combs.json"
    target.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({key: report[key] for key in
                      ("independent_validation_work", "large_queries", "canonical_escape")}, indent=2))
