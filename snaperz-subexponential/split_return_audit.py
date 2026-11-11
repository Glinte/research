"""Charge the product-return constructor and independently check small cycles."""

import hashlib
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep, work_ledger
from recursive_invariant_obstruction import leading_one_return
from snaperz import reference_count, states, sweep
from split_return import count_product_return, product_step, split_first_prime


def small_domains():
    rows = []
    for n in range(1, 10):
        domain = set(states(n))
        table = {}
        constructor_gates = product_gates = product_ticks = 0
        for x in domain:
            ledger = work_ledger()
            after = inverse_sweep(leading_one_return(x, ledger)[0])
            constructor_gates += ledger['gate_evaluations'] + n - 1
            output, clock, trace = product_step(x)
            assert output == after
            first, second = split_first_prime(x)
            product_ticks += clock
            product_gates += clock * (len(first) - 1 + max(0, len(second) - 1))
            table[x] = after, clock, sum(trace)
        remaining = set(domain)
        cycles = source_sweeps = source_gates = 0
        maximum_clock = 0
        while remaining:
            x = start = min(remaining)
            steps = clock = visits = 0
            while True:
                remaining.remove(x)
                x, duration, observed = table[x]
                steps += 1
                clock += duration
                visits += observed
                if x == start:
                    break
            result = count_product_return(start, max_sweeps=10000)
            assert result['status'] == 'complete'
            assert (result['k_period'], result['weighted_period'], result['terminal_visits']) == (steps, clock, visits)
            cycles += 1
            maximum_clock = max(maximum_clock, clock)
            source_sweeps += result['statistics']['source_sweeps']
            source_gates += result['statistics']['source_gates']
        rows.append(dict(width=n, enumerated_states=len(domain), explicit_k_cycles=cycles,
                         original_operator_validation_gates=constructor_gates,
                         product_validation_ticks=product_ticks, product_validation_gates=product_gates,
                         summary_constructor_sweeps=source_sweeps, summary_constructor_gates=source_gates,
                         maximum_weighted_cycle=maximum_clock))
    return rows


def canonical_controls():
    rows = []
    for n in range(1, 25):
        root = (n,) + (0,) * (n - 1)
        first, second = split_first_prime(root)
        assert sweep(first) == root and not second
        result = count_product_return(root)
        reference = reference_count(n)
        assert result['weighted_period'] == reference['period']
        epsilon = result['terminal_parity'] if n >= 2 else 0
        assert epsilon == reference['epsilon']
        assert result['statistics']['source_sweeps'] == reference['period']
        assert result['factor_widths'] == [n, 0]
        rows.append(dict(width=n, source_sweeps=result['statistics']['source_sweeps'],
                         source_gates=result['statistics']['source_gates'],
                         independent_reference_sweeps=reference['period'],
                         independent_reference_gates=(n - 1) * reference['period'],
                         retained_factor_width=n, period=reference['period'], epsilon=epsilon))
    return rows


def split_controls():
    rows = []
    for left, right in ((5, 4), (13, 16), (16, 13), (35, 50)):
        x = (left,) + (0,) * (left - 1) + (right,) + (0,) * (right - 1)
        result = count_product_return(x, max_sweeps=700000)
        assert result['status'] == 'complete'
        assert result['factor_widths'] == [left, right]
        rows.append(dict(root_factor_widths=[left, right], result=result,
                         independent_full_k_replay=False,
                         justification='All-width product-return theorem; both ordinary source cycles are actually constructed and charged.'))
    return rows


def main():
    here = Path(__file__).resolve().parent
    domains, canonical, split = small_domains(), canonical_controls(), split_controls()
    sources = ('split_return.py', 'test_split_return.py', 'split_return_audit.py',
               'split-return-product.md', 'snaperz.py', 'arithmetic_return_family.py',
               'recursive_invariant_obstruction.py', 'gate_group.py')
    result = dict(
        scope='Exact complete K=A^-1 F cycles with product clock and observable; the canonical root retains the full ordinary n-cell problem.',
        small_domain_controls=domains, canonical_nonreduction_controls=canonical,
        split_long_return_controls=split,
        totals=dict(enumerated_states=sum(r['enumerated_states'] for r in domains),
                    explicit_k_cycles=sum(r['explicit_k_cycles'] for r in domains),
                    original_operator_validation_gates=sum(r['original_operator_validation_gates'] for r in domains),
                    product_validation_ticks=sum(r['product_validation_ticks'] for r in domains),
                    product_validation_gates=sum(r['product_validation_gates'] for r in domains),
                    summary_constructor_sweeps=sum(r['summary_constructor_sweeps'] for r in domains)
                        + sum(r['source_sweeps'] for r in canonical)
                        + sum(r['result']['statistics']['source_sweeps'] for r in split),
                    summary_constructor_gates=sum(r['summary_constructor_gates'] for r in domains)
                        + sum(r['source_gates'] for r in canonical)
                        + sum(r['result']['statistics']['source_gates'] for r in split),
                    independent_reference_sweeps=sum(r['independent_reference_sweeps'] for r in canonical)),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources})
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
