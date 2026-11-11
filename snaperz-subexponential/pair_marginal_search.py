"""Optional numerical discovery; exact certificates are verified afterward.

Requires NumPy and SciPy. The main verifier and the theorem do not.
An optimizer's reported optimum is never used as an exact optimality proof.
"""

from fractions import Fraction
from itertools import combinations
from math import lcm
import time

from pair_marginal_obstruction import (BASE_WIDTH, HORIZON, canonical_cycle,
                                      cumulative_profile, direct_stationarity,
                                      initial_history, verify_pair_trade)


def discover():
    import numpy as np
    import scipy
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix

    started = time.monotonic()
    orbit = canonical_cycle(BASE_WIDTH)
    bins, row, column, value = {}, [], [], []
    for t, x in enumerate(orbit):
        y = orbit[(t+1) % len(orbit)]
        for i, j in combinations(range(BASE_WIDTH), 2):
            before, after = (i, j, x[i], x[j]), (i, j, y[i], y[j])
            if before == after:
                continue
            for feature, sign in [(before, -1), (after, 1)]:
                row.append(bins.setdefault(feature, len(bins)))
                column.append(t)
                value.append(sign)
    row.append(len(bins)); column.append(0); value.append(1)
    matrix = coo_matrix((value, (row, column)),
                        shape=(len(bins)+1, len(orbit))).tocsr()
    rhs = np.zeros(matrix.shape[0]); rhs[-1] = 1
    solved = linprog(np.ones(len(orbit)), A_eq=matrix, b_eq=rhs,
                     bounds=(0, 1), method='highs')
    if not solved.success:
        raise RuntimeError(solved.message)
    weights = [Fraction(float(x)).limit_denominator(1000000) for x in solved.x]
    denominator = lcm(*(x.denominator for x in weights))
    numerators = [int(x*denominator) for x in weights]
    if numerators[0] != denominator or min(numerators) < 0 or max(numerators) > denominator:
        raise AssertionError('reconstructed weights violate exact bounds')
    checks = direct_stationarity(orbit, numerators)
    delta = []
    for t, x in enumerate(numerators):
        change = numerators[(t-1) % len(orbit)]-x
        if change:
            after_ones = t-(BASE_WIDTH-1)
            if not 0 <= after_ones <= HORIZON:
                raise AssertionError('found profile is not supported in the autonomous interval')
            delta.append((after_ones, change))
    profile = cumulative_profile(delta, denominator)
    verify_pair_trade(initial_history(BASE_WIDTH), delta)
    if profile['mass_removed'] <= 0:
        raise AssertionError('discovery did not produce a strict undercount')
    return {'status': 'exact_feasible_undercount_verified',
            'width': BASE_WIDTH, 'actual_period': len(orbit),
            'exact_objective': str(Fraction(sum(numerators), denominator)),
            'mass_removed': str(profile['mass_removed']),
            'denominator': denominator, 'delta_numerators': delta,
            'exact_verification': checks,
            'construction_work': {'canonical_sweeps': len(orbit),
                                  'canonical_gates': len(orbit)*(BASE_WIDTH-1),
                                  'lp_variables': matrix.shape[1],
                                  'lp_rows': matrix.shape[0], 'lp_nonzeros': matrix.nnz},
            'solver': {'scipy_version': scipy.__version__, 'method': 'highs',
                       'reported_iterations': solved.nit,
                       'reported_float_objective': solved.fun,
                       'optimality_not_used_as_proof': True},
            'elapsed_seconds': time.monotonic()-started,
            'scope': 'Finite discovery on an explicitly supplied canonical orbit; not a counting algorithm.'}


if __name__ == '__main__':
    import json
    from pathlib import Path
    result = discover()
    target = Path(__file__).with_name('results')/'pair-marginal-discovery.json'
    target.write_text(json.dumps(result, indent=2)+'\n')
    print(result['status'], result['exact_objective'], 'written to', target)
