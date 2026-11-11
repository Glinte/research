"""Finite checks for scalar clocks, with label-generation work charged.

The polynomial degree theorem is proved separately. Finite scalar ranks
on erodible targets are controls, not an asymptotic rank theorem.
"""

from collections import Counter
import hashlib
from itertools import product
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from event_fiber_counting import endpoint_table
from inverse_silence_counting import easy_fibre_clock
from template_synthesis import prefix_color


def affine_target(m, a, prefix=()):
    """The affine witness; any supplied prefix must be Catalan."""
    if type(m) is not int or m < 3 or type(a) is not int or not 1 <= a <= m:
        raise ValueError('m>=3 and 1<=a<=m required')
    prefix = tuple(prefix)
    mass = 0
    for i, value in enumerate(prefix, 1):
        if type(value) is not int or value < 0:
            raise ValueError('Catalan prefix required')
        mass += value
        if mass < i:
            raise ValueError('Catalan prefix required')
    if mass != len(prefix):
        raise ValueError('Catalan prefix required')
    return prefix+(a, m-a)+(0,)*(m-2)+(1,)*m


def bounded_inverse_clock(target, limit, work):
    """Return the first positive inverse hit, or None within the horizon."""
    if type(limit) is not int or limit < 0:
        raise ValueError('nonnegative integer horizon required')
    state = tuple(target)
    if not state or state[-1] != 1:
        raise ValueError('nonempty section target required')
    for elapsed in range(1, limit+1):
        state = inverse_sweep(state)
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state)-1
        if state[-1] == 1:
            return elapsed
    return None


def timer_collapse(target, work):
    """Check the complete shrinking-one-run formula against literal I."""
    target = tuple(target)
    trailing = 0
    for value in reversed(target):
        if value != 1:
            break
        trailing += 1
    if trailing < 2:
        raise ValueError('at least two trailing ones required')
    cut = len(target)-trailing
    state, extractions = target, 0
    for elapsed in range(1, trailing):
        if cut and state[cut-1] > 0:
            extractions += 1
        state = inverse_sweep(state)
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state)-1
        expected = ((1+elapsed-extractions,)
                    +(1,)*(trailing-1-elapsed)+(0,)*elapsed)
        assert state[cut:] == expected
    return extractions


def modular_rank(matrix, prime=1000003):
    """Rank modulo the supplied prime; a lower bound for rational rank."""
    rows = [[value % prime for value in row] for row in matrix]
    rank = 0
    for column in range(len(rows[0]) if rows else 0):
        pivot = next((i for i in range(rank, len(rows)) if rows[i][column]), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        inv = pow(rows[rank][column], -1, prime)
        rows[rank] = [value*inv % prime for value in rows[rank]]
        for i in range(rank+1, len(rows)):
            coefficient = rows[i][column]
            if coefficient:
                rows[i] = [(a-coefficient*b) % prime
                           for a, b in zip(rows[i], rows[rank])]
        rank += 1
    return rank


def erodible_scalar_matrix(rounds, limit=2000000):
    """Full cross matrix on an affine Boolean cube of erodible targets.

    Blocks are R_1||R_1 or R_2. Root append and final one appends prove
    erodibility without a membership traversal. Complete clock labels
    still use literal inverse sweeps, bounded separately for each target.
    """
    if type(rounds) is not int or not 1 <= rounds <= 6:
        raise ValueError('one through six rounds supported by this finite audit')
    words = list(product((0, 1), repeat=rounds))
    matrix, work = [], Counter()
    for left in words:
        row = []
        for right in words:
            blocks = tuple(value for bit in left+right for value in (1+bit, 1-bit))
            target = (4, 0, 0, 0)+blocks+(2, 0, 1, 1, 1)
            assert prefix_color(target[:3]) == second_color(target) == 0
            clock = bounded_inverse_clock(target, limit, work)
            if clock is None:
                return {'rounds': rounds, 'status': 'clock_limit', 'work': dict(work)}
            row.append(clock)
        matrix.append(row)
    return {'rounds': rounds, 'width': 4*rounds+9, 'status': 'complete',
            'dimension': len(words), 'prime': 1000003,
            'rank_mod_prime': modular_rank(matrix), 'clocks': matrix,
            'work': dict(work)}


def normalize_saved_exceptions():
    """Collapse timers; reuse clearly identified, already verified labels."""
    source = Path(__file__).with_name('results')/'inverse-silence-counting.json'
    raw = source.read_bytes()
    saved = json.loads(raw)
    coverage = next(row for row in saved['scalar_fibre_coverage'] if row['width'] == 50)
    records, work = [], Counter()
    for exception in coverage['largest_exceptions']:
        state = tuple(exception['target'])
        trailing = exception['trailing_ones']
        for _ in range(trailing-1):
            state = inverse_sweep(state)
            work['inverse_sweeps'] += 1
            work['inverse_gates'] += len(state)-1
        deficit = trailing-state[-trailing]
        assert state[-trailing+1:] == (0,)*(trailing-1)
        assert sum(state[:-trailing])-len(state[:-trailing]) == deficit > 0
        records.append({'target': exception['target'], 'trailing_ones': trailing,
                        'suffix_deficit': deficit, 'collapsed_state': list(state),
                        'reference_clock': exception['clock'],
                        'remaining_reference_clock': exception['clock']-(trailing-1)})
    return {'source': str(source.name), 'source_sha256': hashlib.sha256(raw).hexdigest(),
            'label_status': 'reused verified canonical labels; no long wait replayed',
            'records': records, 'normalization_work': dict(work)}


def audit(max_width=11, max_m=40, rank_rounds=4):
    full_domain, totals = [], Counter()
    for width in range(1, max_width+1):
        table, table_work = endpoint_table(width)
        counts, timer_work = Counter(), Counter()
        for target, clock in Counter(table.values()).items():
            predicted, cost = easy_fibre_clock(target)
            trailing = cost['trailing_ones']
            minimum = 1 if trailing == 1 else 2*trailing-2
            assert clock >= minimum
            assert (predicted is not None) == (clock == minimum)
            counts['targets'] += 1
            counts['minimum_clock' if clock == minimum else 'larger_clock'] += 1
            if trailing >= 2:
                extractions = timer_collapse(target, timer_work)
                assert (extractions == 0) == (clock == minimum)
            timer_work['prefix_test_sweeps'] += cost['inverse_sweeps']
            timer_work['prefix_test_gates'] += cost['inverse_gates']
        full_domain.append({'width': width, 'counts': dict(counts),
                            'label_work': table_work, 'check_work': dict(timer_work)})

    affine_rows = []
    prefixes = ((), (1,), (4, 0, 0, 0), (5, 0, 0, 0, 0))
    for m in range(3, max_m+1):
        work = Counter()
        for prefix in prefixes:
            for a in range(1, m+1):
                target = affine_target(m, a, prefix)
                hit = bounded_inverse_clock(target, 2*m-2, work)
                assert hit == (None if a == 1 else 2*m-2)
                if len(prefix) >= 4:
                    assert prefix_color(target[:3]) == second_color(target) == 0
        affine_rows.append({'m': m, 'targets': 4*m, 'degree_lower_bound': m-1,
                            'widths': [2*m+len(prefix) for prefix in prefixes],
                            'work': dict(work)})
        totals.update(work)

    # Prevent extrapolating the affine theorem to the erodible domain.
    # This fixed guard passed every a through m=12, then failed at m=13.
    guard_failure = (2, 0, 2, 11)+(0,)*11
    classifier = ErasureClassifier()
    core, _ = classifier.classify(guard_failure)
    assert core == len(guard_failure) == 15
    colored_failure = affine_target(4, 2, (4, 0, 0, 0))
    colored_core, _ = classifier.classify(colored_failure)
    assert colored_core > 0
    assert prefix_color(colored_failure[:3]) == second_color(colored_failure) == 0

    return {
        'scope': 'minimum-clock theorem and full-domain polynomial degree; finite erodible scalar ranks only',
        'full_domain_checks': full_domain,
        'affine_witness_checks': affine_rows, 'affine_total_work': dict(totals),
        'nonerodible_scope_controls': {
            'root_two_guard': {'state': guard_failure, 'core_width': core},
            'joint_color_affine_target': {'state': colored_failure, 'core_width': colored_core},
            'membership_work': classifier.statistics(),
        },
        'normalized_canonical_exceptions': normalize_saved_exceptions(),
        'erodible_scalar_matrices': [erodible_scalar_matrix(r) for r in range(1, rank_rounds+1)],
    }


if __name__ == '__main__':
    import sys
    result = audit()
    output = json.dumps(result, indent=2)+'\n'
    if len(sys.argv) > 1:
        Path(sys.argv[1]).write_text(output)
    else:
        print(output, end='')
