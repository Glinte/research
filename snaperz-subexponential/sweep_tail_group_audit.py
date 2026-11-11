"""Bounded finite controls and arithmetic certificates for two sweep operators.

No canonical period is an input or an output. All enumerated domains and
literal witness replays are reported; the eventual theorem is analytic.
"""

from collections import defaultdict
import hashlib
import json
from pathlib import Path

from gate_group import gate_power, least_block
from snaperz import states, sweep
from sweep_tail_group import (block_witness, first_gate_fibre, leading_one_lift,
                              prime_support_certificate, tail_sweep, zero_second_lift)


def literal_gate(state, i):
    out = list(state)
    a, b = out[i:i + 2]
    if a == 1:
        out[i:i + 2] = b + 1, 0
    elif a >= 2:
        out[i:i + 2] = a - 1, b + 1
    return tuple(out)


def literal_tail(state):
    for i in range(1, len(state) - 1):
        state = literal_gate(state, i)
    return state


def domain_controls():
    rows = []
    for n in range(2, 10):
        domain = tuple(states(n))
        index = {x: i for i, x in enumerate(domain)}
        fibres = defaultdict(set)
        for x in domain:
            fibres[first_gate_fibre(x)].add(x)
            assert tail_sweep(x) == literal_tail(x)
            assert sweep(x) == tail_sweep(literal_gate(x, 0))
        lower = tuple(states(n - 1))
        assert set(fibres) == set(lower)
        cycle_entries = 0
        for y in lower:
            start = leading_one_lift(y)
            x, seen = start, set()
            while x not in seen:
                seen.add(x)
                x = literal_gate(x, 0)
                cycle_entries += 1
            assert x == start and seen == fibres[y]
            assert tail_sweep(start) == leading_one_lift(sweep(y))
            assert tail_sweep(zero_second_lift(y)) == zero_second_lift(tail_sweep(y))
        generators = tuple(tuple(index[f(x)] for x in domain)
                           for f in (sweep, literal_tail))
        assert all(sorted(g) == list(range(len(domain))) for g in generators)
        root = index[(n,) + (0,) * (n - 1)]
        pending, seen, edges = [root], {root}, 0
        while pending:
            x = pending.pop()
            for g in generators:
                edges += 1
                if g[x] not in seen:
                    seen.add(g[x])
                    pending.append(g[x])
        assert len(seen) == len(domain)
        row = dict(width=n, enumerated_states=len(domain), enumerated_lower_states=len(lower),
                   first_gate_fibres=len(fibres), first_gate_cycle_entries=cycle_entries,
                   one_step_factorization_checks=len(domain), lifted_action_checks=2 * len(lower),
                   joint_reachable_states=len(seen), joint_reachability_edges=edges,
                   explicit_generator_table_entries=2 * len(domain))
        if n <= 7:
            checks, work = 0, {}
            for other in range(len(domain)):
                if other == root:
                    continue
                block, paid = least_block(generators, root, other)
                assert len(block) == len(domain)
                checks += 1
                for key, value in paid.items():
                    work[key] = work.get(key, 0) + value
            row.update(primitivity_pair_checks=checks, primitivity_work=work,
                       permutation_validation_entries=checks * 2 * len(domain))
        rows.append(row)
    return rows


def composite_witness_controls():
    checks = first_gates = tails = tail_gates = 0
    for n in range(4, 129):
        for k in range(2, n):
            if n % k:
                continue
            row = block_witness(n, k)
            x = (n,) + (0,) * (n - 1)
            for _ in range(k):
                x = literal_gate(x, 0)
                first_gates += 1
            for _ in range(k - 1):
                x = literal_tail(x)
                tails += 1
                tail_gates += n - 2
            assert x == row['state']
            assert x[0] + x[1] == row['first_gate_cycle_length']
            assert row['first_gate_cycle_length'] % k
            checks += 1
    return dict(max_width=128, divisor_witnesses=checks,
                literal_first_gates=first_gates, literal_tail_sweeps=tails,
                literal_tail_gates=tail_gates)


def support_controls():
    rows = []
    for n in range(5, 11):
        certificate = prime_support_certificate(n)
        exponent = certificate['first_gate_exponent']
        domain = set(states(n))
        count, moved, prime_cycles = len(domain), 0, 0
        while domain:
            start = min(domain)
            cycle, x = [], start
            while x in domain:
                cycle.append(x)
                domain.remove(x)
                x = literal_gate(x, 0)
            assert x == start
            prime_cycles += len(cycle) == certificate['prime']
            for phase, x in enumerate(cycle):
                after = gate_power(x, 0, exponent)
                assert after == cycle[(phase + exponent) % len(cycle)]
                assert (after != x) == (x[0] + x[1] == certificate['prime'])
                moved += after != x
        assert 0 < moved <= certificate['support_upper_bound']
        assert moved == certificate['prime'] * prime_cycles
        rows.append(dict(width=n, enumerated_states=count, literal_first_gates=count,
                         cycle_table_entries=count, modular_gate_evaluations=count,
                         actual_support=moved, isolated_prime_cycles=prime_cycles,
                         support_upper_bound=certificate['support_upper_bound']))
    return rows


def main():
    here = Path(__file__).resolve().parent
    domains = domain_controls()
    witnesses = composite_witness_controls()
    supports = support_controls()
    sources = ('sweep_tail_group.py', 'test_sweep_tail_group.py',
               'sweep_tail_group_audit.py', 'sweep-tail-group.md',
               'gate_group.py', 'gate-group-obstruction.md', 'snaperz.py')
    result = dict(
        scope='Shared nonconstant linear/affine encodings of full and tail sweeps; no canonical counting time lower bound.',
        mathematical_inputs=[
            dict(theorem='Jordan prime-cycle theorem', url='https://arxiv.org/pdf/1209.5169'),
            dict(theorem='Primitive group minimum-degree bounds, Theorem 9.3 and Corollary 9.6',
                 url='https://people.cs.uchicago.edu/~laci/papers/uni-update.pdf'),
            dict(theorem='Prime number theorem: largest prime <= n is n-o(n)')],
        joint_action_controls=domains, composite_block_controls=witnesses,
        isolated_support_controls=supports,
        dimension_certificates=[prime_support_certificate(n)
                                for n in (5, 6, 8, 10, 12, 16, 21, 32, 35, 50, 69, 128, 1000)],
        totals=dict(
            enumerated_state_records=sum(r['enumerated_states'] + r['enumerated_lower_states'] for r in domains)
                                    + sum(r['enumerated_states'] for r in supports),
            first_gate_fibre_cycle_entries=sum(r['first_gate_cycle_entries'] for r in domains),
            lifted_action_checks=sum(r['lifted_action_checks'] for r in domains),
            primitivity_pair_checks=sum(r.get('primitivity_pair_checks', 0) for r in domains),
            primitivity_generator_edges=sum(r.get('primitivity_work', {}).get('generator_edges', 0) for r in domains),
            support_cycle_table_entries=sum(r['cycle_table_entries'] for r in supports),
            canonical_period_traversals=0),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources})
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
