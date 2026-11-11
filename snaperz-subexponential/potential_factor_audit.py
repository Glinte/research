"""Finite checks for potential-corrected shared factors; all work is explicit."""

from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import gcd
from pathlib import Path
import time

from arithmetic_return_family import work_ledger
from joint_factor_obstruction import factor_statistics, observable_factor
from potential_factor import (cycle_means, mean_level_bound,
                              permutation_cycles, potential_certificate,
                              verify_potential_certificate)
from recursive_invariant_obstruction import leading_one_return
from snaperz import catalan_number, states, sweep


def serial_certificate(certificate):
    return {**certificate, 'clock': list(map(str, certificate['clock'])),
            'potential': list(map(str, certificate['potential']))}


def audit(max_width=12):
    started, rows, work = time.monotonic(), [], Counter()
    for n in range(1, max_width+1):
        domain = list(states(n))
        index = {x: i for i, x in enumerate(domain)}
        a = [index[sweep(x)] for x in domain]
        return_work = work_ledger()
        f = [index[leading_one_return(x, return_work)[0]] for x in domain]
        clock = [x[0]+1 for x in domain]
        assert sum(clock) == catalan_number(n+1)
        # Independently replay the larger physical first returns. This
        # verifies the weights and endpoints, not just cycle averages.
        for i, x in enumerate(domain):
            physical = (1,)+x
            for step in range(clock[i]):
                physical = sweep(physical)
                assert (physical[0] == 1) == (step == clock[i]-1)
            assert physical == (1,)+domain[f[i]]

        means = cycle_means(f, clock)
        bound = mean_level_bound(means)
        labels, refinement = observable_factor([a, f], means)
        expected = 1 if n == 2 else len(domain)
        assert refinement['factor_states'] == expected
        certificate = potential_certificate(f, clock, labels)
        assert verify_potential_certificate(f, clock, certificate)
        assert factor_statistics([a, f], certificate['labels'])['jointly_transitive']
        integer_possible = True
        try:
            integer = potential_certificate(f, clock, labels, integral=True)
            assert verify_potential_certificate(f, clock, integer)
        except ValueError:
            integer_possible = False
        assert integer_possible == (n != 2)
        integer_total_bound = len(domain)//gcd(len(domain), sum(clock))
        assert integer_total_bound == (n+2)//gcd(n+2, 6)

        work['domain_states_generated'] += len(domain)
        work['ordinary_sweeps_for_tables'] += len(domain)
        work['ordinary_gates_for_tables'] += len(domain)*(n-1)
        work['physical_return_sweeps'] += sum(clock)
        work['physical_return_gates'] += n*sum(clock)
        work['refinement_rows'] += refinement['refinement_rows']
        work['successor_label_reads'] += refinement['successor_label_reads']
        for name, value in return_work.items():
            work['return_table_'+name] += value
        rows.append({'width': n, 'states': len(domain),
                     'F_cycles': sum(1 for _ in permutation_cycles(f)),
                     'mean_bound': bound, 'rational_clock_factor': refinement,
                     'integer_clock_on_that_factor': integer_possible,
                     'integer_clock_total_lower_bound': integer_total_bound,
                     'table_construction': return_work,
                     'physical_return_check': {'sweeps': sum(clock),
                                               'gates': n*sum(clock)},
                     'certificate_equations_checked': len(domain),
                     'cycle_mean_state_visits': len(domain)})
        print('Verified potential-clock factor at width', n,
              'with', refinement['factor_states'], 'states.', flush=True)

    # Rational weights genuinely evade the isolated-unit-cycle theorem;
    # integer charge two attains the bound with a fibre of size two.
    f = [(i+1) % 6 for i in range(6)]
    a = [(i+2) % 6 for i in range(6)]
    labels, unit = [i % 3 for i in range(6)], [1, 0, 0, 0, 0, 0]
    statistics = factor_statistics([a, f], labels)
    rational = potential_certificate(f, unit, labels)
    assert sum(rational['clock']) == Fraction(1, 2)
    try:
        potential_certificate(f, unit, labels, integral=True)
    except ValueError:
        pass
    else:
        raise AssertionError('integer unit charge incorrectly accepted')
    double = potential_certificate(f, [2*x for x in unit], labels, integral=True)
    assert sum(double['clock']) == 1
    controls = {'A': a, 'F': f, 'factor_statistics': statistics,
                'unit_charge_rational_certificate': serial_certificate(rational),
                'unit_charge_integer_rejected': True,
                'double_charge_integer_certificate': serial_certificate(double)}

    base = Path(__file__).parent
    sources = ['potential_factor.py', 'potential_factor_audit.py',
               'joint_factor_obstruction.py', 'recursive_invariant_obstruction.py',
               'arithmetic_return_family.py', 'snaperz.py', 'sixteen_section.py']
    return {'status': 'verified', 'max_width': max_width, 'finite_clock_factors': rows,
            'principal_work': dict(work), 'isolated_charge_controls': controls,
            'source_sha256': {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                              for name in sources},
            'elapsed_seconds': time.monotonic()-started,
            'limitations': [
                'Full-domain enumeration and refinement are charged; this is not a subexponential constructor.',
                'Duration-only injectivity at widths 3 through max_width is finite evidence, not an all-width theorem.',
                'The all-width isolated-charge theorem needs a shared autonomous representation, joint transitivity, and integer quotient charges.',
                'Arbitrary rational charges, implicit encodings, scheduled interfaces, and direct static counting remain outside that exponential-table theorem.',
                'Principal operation counts omit validation, hashing, and rational arithmetic bit costs; no runtime bound is inferred from them.']}


if __name__ == '__main__':
    result = audit()
    target = Path(__file__).with_name('results')/'potential-factor-obstruction.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print('Wrote', target, flush=True)
