"""Independent certificates, full-state return checks, and charged counters."""
from collections import Counter
from itertools import product
from pathlib import Path
import hashlib
import json

from scalar_counter import _advance
from snaperz import states
from unimodal_return_kernel import PowerOracle, raw_return, count_canonical
from unimodal_kernel_classification import (classification_certificate, classified_kernel,
                                           all_one_terminal_return)


def scalar(state, work, category):
    a = list(state)
    _advance(a)
    work[category+'_sweeps'] += 1
    work[category+'_gates'] += len(a)-1
    return tuple(a)


def check_stream(carry, word, work):
    values = scalar((carry,)+word, work, 'certificate')
    return values[:-1], values[-1]


def verify_certificate(certificate):
    work, current = Counter(), (1,)*16
    for t in range(1, 437):
        current = scalar(current, work, 'certificate')
        assert current[-1] == int(t == 436)
        if t == 435:
            assert current == tuple(certificate['quiet_block_at_435'])
    quiet = tuple(certificate['quiet_block_at_435'])
    prefix, bulk, suffix = quiet, quiet, quiet+(1,)
    for row in certificate['repeated_block_steps']:
        pp, c = check_stream(0, prefix, work)
        bb, bc = check_stream(c, bulk, work)
        ss, sc = check_stream(c, suffix, work)
        assert c == bc == 1 and pp[0] == 0
        assert pp[1:] == tuple(row['prefix'])
        assert bb == tuple(row['bulk'])
        assert ss+(sc,) == tuple(row['suffix'])
        prefix, bulk, suffix = pp[1:], bb, ss+(sc,)
    assert check_stream(0, prefix, work)[1] == 1
    for carry in (0, 1):
        assert check_stream(carry, bulk, work)[1] == 0
        ss, sc = check_stream(carry, suffix, work)
        assert (ss+(sc,))[-8:] == (1,)+(0,)*7
    # The finite base cases are checked from full canonical cycles, not
    # from the kernel certifier's descending-pile implementation.
    for row in certificate['finite_widths']:
        n = row['removed']+1
        root = (n,)+(0,)*(n-1)
        current, bits = root, []
        while True:
            bits.append(current[-1])
            current = scalar(current, work, 'base_cycle')
            if current == root:
                break
        runs = sum(b and (i == 0 or not bits[i-1]) for i, b in enumerate(bits))
        assert (runs == 1) == (row['status'] == 'certified')
        if runs == 1:
            assert sum(bits) == row['first_contact']
            assert len(bits) == 2*row['removed']+sum(bits)-1
    return dict(work)


def check_return(kernel, reduced, work):
    oracle = PowerOracle(work)
    edge = raw_return(kernel, reduced, oracle)
    r = kernel.removed
    current = (reduced[0]+r,)+(0,)*r+reduced[1:]
    visits = 0
    for t in range(1, edge['clock']+1):
        visits += current[-1]
        current = scalar(current, work, 'reference_return')
        in_section = current[0] >= r+1 and not any(current[1:r+1])
        assert in_section == (t == edge['clock'])
    assert (current[0]-r,)+current[r+1:] == edge['endpoint']
    assert visits == edge['terminal_sum']
    work['verified_returns'] += 1


def return_audit():
    canonical, arbitrary = Counter(), Counter()
    for r in (1, 2, 3, 4, 8, 16):
        kernel = classified_kernel(r)
        for m in range(1, 7):
            for reduced in states(m):
                check_return(kernel, reduced, canonical)
        for m in range(1, 5):
            for reduced in product(range(5), repeat=m):
                if reduced[0] >= 1 and sum(reduced) <= 4:
                    check_return(kernel, reduced, arbitrary)
    return {'canonical_residual_widths': [1, 6], 'canonical_work': dict(canonical),
            'arbitrary_residual_widths': [1, 4], 'arbitrary_mass_cap': 4,
            'arbitrary_work': dict(arbitrary)}


def counter_audit():
    work, reference, cache, rows = Counter(), Counter(), {}, []
    for r in (1, 2, 3, 4, 8, 16):
        kernel = classified_kernel(r)
        for m in range(1, 9):
            row = count_canonical(kernel, m, PowerOracle(work))
            n = r+m
            if n not in cache:
                root = (n,)+(0,)*(n-1)
                current, period, visits = root, 0, 0
                while True:
                    visits += current[-1]
                    current = scalar(current, reference, 'canonical')
                    period += 1
                    if current == root:
                        break
                cache[n] = (period, visits)
            assert (row['period'], row['terminal_visits']) == cache[n]
            if m == 3:
                assert row['period'] == kernel.three_cell_period()
            row['removed'] = r
            rows.append(row)
    control_work = Counter()
    control = count_canonical(classified_kernel(16), 3, PowerOracle(control_work))
    return {'residual_widths': [1, 8], 'work': dict(work),
            'reference_work': dict(reference), 'rows': rows,
            'width_19_control': {'result': control, 'construction_work': dict(control_work)}}


def block_expansion_audit(certificate):
    work = Counter()
    last = certificate['repeated_block_steps'][-1]
    for h in range(2, 33):
        current = (1,)*(16*h+1)
        for _ in range(443):
            current = scalar(current, work, 'expanded_block')
        expected = tuple(last['prefix'])+tuple(last['bulk'])*(h-2)+tuple(last['suffix'])
        assert current == expected
        current = scalar(current, work, 'expanded_block')
        assert current[-8:] == (1,)+(0,)*7
        work['expanded_instances'] += 1
    return {'block_counts': [2, 32], 'work': dict(work)}


def large_head_audit():
    work, a = Counter(), 10**100
    kernel = classified_kernel(16)
    edge = raw_return(kernel, (a, 0, 0, 0), PowerOracle(work))
    current, total = (1,)*19+(a-3,), (a-3)*(a-4)//2
    for _ in range(451):
        total += current[-1]
        current = scalar(current, work, 'late_source_reference')
    assert (current[0]-16,)+current[17:] == edge['endpoint']
    assert total == edge['terminal_sum']
    return {'scope': 'Actual noncanonical arbitrary-mass return; the initial pipeline is summed arithmetically.',
            'source_width': 20, 'head_parameter': a, 'result': edge, 'work': dict(work)}


def all_one_audit():
    work = Counter()
    for n in range(1, 129):
        answer = all_one_terminal_return(n, work)
        current, visits = (1,)*n, 0
        for t in range(1, answer.clock+1):
            visits += current[-1]
            current = scalar(current, work, 'terminal_return_reference')
            assert bool(current[-1]) == (t == answer.clock)
        assert current == answer.materialize(n) and visits == 1
    huge_work = Counter()
    huge = all_one_terminal_return(10**100, huge_work)
    for part in (huge.prefix, huge.block, huge.suffix):
        slack = 0
        for value in part:
            slack += value-1
            assert slack >= 0
        assert slack == 0
    assert len(huge.prefix)+len(huge.block)*huge.copies+len(huge.suffix) == huge.width
    assert huge.at(huge.width-1) == 1
    return {'widths': [1, 128], 'work': dict(work),
            'large_canonical_control': {'width': huge.width, 'clock_from_all_ones': huge.clock,
                                        'clock_from_root': huge.width-1+huge.clock,
                                        'terminal_visits': huge.terminal_visits,
                                        'stored_endpoint_coordinates': len(huge.prefix)+len(huge.block)+len(huge.suffix),
                                        'construction_work': dict(huge_work)}}


def main():
    construction = Counter()
    certificate = classification_certificate(construction)
    result = {'classification_certificate': certificate,
              'certificate_construction_work': dict(construction),
              'independent_certificate_work': verify_certificate(certificate),
              'returns': return_audit(), 'counters': counter_audit(),
              'expanded_blocks': block_expansion_audit(certificate),
              'large_head': large_head_audit(), 'all_one_returns': all_one_audit()}
    names = ['unimodal_return_kernel.py', 'unimodal_kernel_classification.py',
             'unimodal_return_kernel_audit.py', 'test_unimodal_return_kernel.py',
             'scalar_counter.py', 'snaperz.py', 'arithmetic_return_family.py']
    result['source_sha256'] = {name: hashlib.sha256(Path(name).read_bytes()).hexdigest()
                               for name in names}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
