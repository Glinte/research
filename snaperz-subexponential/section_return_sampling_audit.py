"""Exhaustive return towers, exact input multiplicities, and cold random labels."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import random

from arithmetic_return_family import (CANONICAL_FAMILIES, decode_canonical,
                                       inverse_sweep, work_ledger)
from inverse_silence_counting import easy_fibre_clock
from section_return_sampling import (censor_bound, clock_bound, rotate_bridge,
                                     sample_return, section_return)
from snaperz import catalan_number, states, sweep


def reflection_certificate():
    u = (2, 0, 2, 0, 2, 1, 1, 0)
    v = (10, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 1, 3, 0, 0, 0)
    p, b, s = u + v, v, (9,) + (0,) * 8
    work, rows = Counter(), []

    def feed(word, carry):
        output = []
        for right in word:
            if carry == 0:
                left, carry = 0, right
            elif carry == 1:
                left, carry = right + 1, 0
            else:
                left, carry = carry - 1, right + 1
            output.append(left)
            work['local_gate_checks'] += 1
        return tuple(output), carry

    for t in range(1, 8):
        prefix, carry = feed(p, 0)
        block, exit_carry = feed(b, carry)
        suffix, bit = feed(s, carry)
        assert exit_carry == carry and bit == 0 and prefix[0] == 0
        p, b, s = prefix[1:], block, suffix + (bit,)
        rows.append(dict(time=t, carry=carry, prefix=p, block=b, suffix=s, terminal_bit=bit))
    prefix, carry = feed(p, 0)
    first, after_first = feed(b, carry)
    repeated, after_repeat = feed(b, after_first)
    assert (carry, after_first, after_repeat) == (0, 1, 1)
    endings = {a: feed(s, a) for a in (0, 1)}
    assert all(bit == 1 for _, bit in endings.values())
    rows.append(dict(time=8, prefix=prefix[1:], first_block=first, repeated_block=repeated,
                     carries=[carry, after_first, after_repeat], suffix_outputs=endings))

    comparisons, physical, family_work = [], Counter(), work_ledger()
    for q in (1, 2, 4, 8, 16):
        n = 16 * q + 17
        entrance = u + v * q + (9,) + (0,) * 8
        x, pre_visits = (n,) + (0,) * (n - 1), 0
        for t in range(1, n + 451):
            pre_visits += x[-1]
            x = sweep(x)
            physical['sweeps'] += 1
            physical['gates'] += n - 1
            if t == n + 442:
                assert x == entrance
            if n + 442 < t < n + 450:
                assert x[-1] == 0
            marker = x[0] >= 17 and not any(x[1:17])
            assert marker == (t == n + 450)
        assert x[-1] == 1 and pre_visits == 436
        residual = (n - 16,) + (0,) * (n - 17)
        reduced, duration = CANONICAL_FAMILIES[16].step(residual, family_work)
        assert duration == n + 450
        assert decode_canonical(reduced, 16, family_work) == x
        comparisons.append(dict(width=n, copies=q, known_return_clock=duration,
                                continuation_clock=8, pre_step_visits=pre_visits,
                                post_step_visits=pre_visits + 1, endpoint_sha256=sha256(repr(x).encode()).hexdigest()))
    return dict(all_copy_certificate=rows, certificate_work=dict(work), comparisons=comparisons,
                physical_work=dict(physical), known_family_work=family_work,
                conclusion='the eight-sweep continuation is the existing sixteen-cell return')


def audit():
    bridge_work, multiplicities = Counter(), []
    for m in range(9):
        outputs = Counter()
        for chosen in combinations(range(2 * m + 1), m):
            bridge = [0] * (2 * m + 1)
            for j in chosen:
                bridge[j] = 1
            outputs[rotate_bridge(bridge, bridge_work)] += 1
            bridge_work['bridges'] += 1
        targets = set(states(m))
        bridge_work['reference_states'] += len(targets)
        bridge_work['reference_coordinates'] += m * len(targets)
        assert set(outputs) == targets
        assert set(outputs.values()) == {2 * m + 1}
        multiplicities.append(dict(width=m, bridges=sum(outputs.values()), states=len(outputs), multiplicity=2 * m + 1))

    reference, constructor, widths = Counter(), Counter(), []
    for n in range(1, 12):
        seen, forward, backward, active, quiet = set(), {}, {}, 0, 0
        for source in states(n):
            reference['generated_states'] += 1
            reference['generated_coordinates'] += n
            if source in seen:
                continue
            x, cycle = source, []
            while x not in seen:
                seen.add(x)
                cycle.append(x)
                x = sweep(x)
                reference['sweeps'] += 1
                reference['gates'] += n - 1
            visits = [i for i, x in enumerate(cycle) if x[-1]]
            if not visits:
                quiet += len(cycle)
                continue
            active += len(cycle)
            for j, index in enumerate(visits):
                nxt = visits[(j + 1) % len(visits)]
                clock = (nxt - index) % len(cycle) or len(cycle)
                forward[cycle[index]] = (cycle[nxt], clock)
                backward[cycle[nxt]] = (cycle[index], clock)
        assert len(forward) == len(backward) == catalan_number(n - 1)
        assert active + quiet == catalan_number(n)
        assert sum(clock for _, clock in forward.values()) == active
        rows, histograms = [], []
        for direction, targets in (('forward', forward), ('inverse', backward)):
            histogram, clocks_by_stratum, endpoints = Counter(), {l: [] for l in range(1, n + 1)}, set()
            for source, (endpoint, clock) in targets.items():
                result = section_return(source, direction=direction, sweep_cap=2000, work=constructor)
                assert result['status'] == 'complete'
                assert (result['endpoint'], result['clock'], result['terminal_visits']) == (endpoint, clock, 1)
                endpoints.add(endpoint)
                histogram[clock] += 1
                for length in range(1, n + 1):
                    if source[-length:] != (1,) * length:
                        break
                    clocks_by_stratum[length].append(clock)
            assert endpoints == set(targets)
            histograms.append(histogram)
            for length, clocks in clocks_by_stratum.items():
                assert len(clocks) == catalan_number(n - length)
                assert sum(clocks) <= active
                mean, bound = Fraction(sum(clocks), len(clocks)), clock_bound(n, length)
                assert mean <= bound < 4 ** length
                for cap in (0, 1, 2, 4, 16, 64, 256):
                    assert Fraction(sum(c > cap for c in clocks), len(clocks)) <= censor_bound(n, length, cap)
                    reference['stratum_censor_checks'] += 1
                if direction == 'inverse' and length >= 2:
                    assert min(clocks) >= 2 * length - 2
                rows.append(dict(direction=direction, min_ones=length, sources=len(clocks),
                                 clock_sum=sum(clocks), mean=str(mean), mean_bound=str(bound)))
        assert histograms[0] == histograms[1]
        widths.append(dict(width=n, active_states=active, quiet_states=quiet, section_states=len(forward),
                           gap_histogram=dict(sorted(histograms[0].items())), strata=rows))

    random_rows, random_reference, rule_work = [], Counter(), Counter()
    configurations = [(n, length, 200) for n in (16, 50, 128, 512) for length in (1, 3, 5)] + [(4096, 3, 32)]
    for n, length, count in configurations:
        seed = 20261110 + 100 * n + length
        rng, work, histogram, digest = random.Random(seed), Counter(), Counter(), sha256()
        baseline, examples = Counter(), []
        for _ in range(count):
            result = sample_return(n, rng, min_ones=length, direction='inverse', sweep_cap=2000, work=work)
            digest.update(json.dumps(result, sort_keys=True).encode() + b'\n')
            predicted, cost = easy_fibre_clock(result['source'])
            rule_work['prefix_sweeps'] += cost['inverse_sweeps']
            rule_work['prefix_gates'] += cost['inverse_gates']
            rule_work['trailing_coordinate_checks'] += cost['trailing_ones'] + int(cost['trailing_ones'] < n)
            baseline['easy' if predicted is not None else 'unresolved'] += 1
            if result['status'] == 'complete':
                clock = result['clock']
                histogram[clock] += 1
                if predicted is not None:
                    assert predicted == clock
                else:
                    assert clock > 2 * cost['trailing_ones'] - 2
                    baseline['unresolved_completed_clock'] += clock
                    if n <= 128:
                        examples.append(result)
                # A separate forward implementation checks the entire reverse
                # edge and that no intermediate terminal visit was hidden.
                x = result['endpoint']
                for t in range(1, clock + 1):
                    x = sweep(x)
                    random_reference['sweeps'] += 1
                    random_reference['gates'] += n - 1
                    assert x[-1] == int(t == clock)
                assert x == result['source']
            else:
                assert 'clock' not in result and result['clock_lower_bound'] == 2001
                x = result['source']
                for _ in range(2000):
                    x = inverse_sweep(x)
                    random_reference['sweeps'] += 1
                    random_reference['gates'] += n - 1
                    assert x[-1] == 0
                assert x == result['current_state']
                baseline['censored_lower_clock_sum'] += 2001
        examples = sorted(examples, key=lambda row: row['clock'], reverse=True)[:2]
        random_rows.append(dict(width=n, min_ones=length, count=count, seed=seed, sweep_cap=2000,
                                work=dict(work), complete_gap_histogram=dict(sorted(histogram.items())),
                                theoretical_mean_bound=str(clock_bound(n, length)),
                                theoretical_censor_probability_bound=str(censor_bound(n, length, 2000)),
                                baseline=dict(baseline), hard_examples=examples, records_sha256=digest.hexdigest()))

    canonical_source = (1,) * 16
    canonical_work = Counter()
    first = section_return(canonical_source, direction='forward', sweep_cap=None, work=canonical_work)
    second = section_return(first['endpoint'], direction='forward', sweep_cap=None, work=canonical_work)
    assert (first['clock'], second['clock'], second['endpoint']) == (436, 30, canonical_source)
    capped = section_return(canonical_source, direction='forward', sweep_cap=100, work=canonical_work)
    assert capped['status'] == 'censored' and 'clock' not in capped

    return dict(status='verified', bridge_multiplicities=multiplicities, bridge_work=dict(bridge_work),
                exhaustive_reference_work=dict(reference), exhaustive_constructor_work=dict(constructor),
                widths=widths, random_samples=random_rows, random_reference_work=dict(random_reference),
                baseline_rule_work=dict(rule_work),
                canonical_scope_control=dict(width=16, gaps=[436, 30], mean=233,
                                             uniform_mean_bound=str(clock_bound(16)), capped=capped,
                                             work=dict(canonical_work)),
                reflection_probe=reflection_certificate(),
                limitations=['uniform section law, not uniform canonical phases',
                             'expected sampling work, not a worst-case return bound',
                             'censored records have no exact return clock',
                             'no claim that finite-width means converge to the Boltzmann mean',
                             'no subexponential canonical counter'])


if __name__ == '__main__':
    result, source = audit(), Path(__file__).parent
    names = ('section_return_sampling.py', 'section_return_sampling_audit.py', 'test_section_return_sampling.py',
             'snaperz.py', 'arithmetic_return_family.py', 'inverse_silence_counting.py',
             'unimodal_kernel_classification.py')
    result['source_sha256'] = {name: sha256((source / name).read_bytes()).hexdigest() for name in names}
    destination = source / 'results' / 'section-return-sampling.json'
    destination.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print(json.dumps(dict(status=result['status'], exhaustive_states=result['exhaustive_reference_work']['generated_states'],
                          exact_edges=result['exhaustive_constructor_work']['completed_returns'],
                          random_samples=sum(row['count'] for row in result['random_samples']),
                          censored_samples=sum(row['work'].get('censored_returns', 0) for row in result['random_samples']),
                          result=str(destination)), sort_keys=True))
