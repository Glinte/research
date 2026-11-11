"""Exact canonical membership with a polynomial rejection filter.

The bounded section test is complete for its invariant suspension, not
for the root orbit. Remaining membership is searched on a smaller return
cycle with an explicit budget. No precomputed orbit or period is used.
"""

from dataclasses import dataclass

from arithmetic_return_family import CANONICAL_FAMILIES, tail_power, work_ledger
from cubic_boolean_invariants import root_patterns
from scalar_counter import _advance
from sixteen_section import is_catalan
from snaperz import catalan_number


def suspension_size(width, removed):
    if removed not in CANONICAL_FAMILIES or width <= removed:
        raise ValueError('a certified reduction smaller than the width is required')
    m = width-removed
    constant = CANONICAL_FAMILIES[removed].constant
    return catalan_number(m+1)+(constant-1)*catalan_number(m)


def normalize_to_section(state, removed=16):
    """Decide membership in the whole suspension in at most B-1 sweeps.

    B=width-removed+family.constant bounds every section gap. A successful
    query returns the next section's reduced coordinates. An unsuccessful
    one certifies that the entire cycle misses that section.
    """
    initial = tuple(state)
    if not is_catalan(initial):
        raise ValueError('nonempty Catalan state required')
    width = len(initial)
    if removed not in CANONICAL_FAMILIES or width <= removed:
        raise ValueError('a certified reduction smaller than the width is required')
    bound = width-removed+CANONICAL_FAMILIES[removed].constant
    current = list(initial)
    decode_work = work_ledger()
    for elapsed in range(bound):
        if current[0] >= removed+1 and not any(current[1:removed+1]):
            reduced = tail_power((current[0]-removed,)+tuple(current[removed+1:]),
                                 removed-1, decode_work)
            assert is_catalan(reduced)
            result = {'status': 'in_suspension', 'reduced_state': reduced,
                      'section_state': tuple(current)}
            break
        if elapsed+1 < bound:
            _advance(current)
    else:
        result = {'status': 'outside_suspension'}
    return {**result, 'width': width, 'removed': removed, 'max_gap': bound,
            'normalization_sweeps': elapsed,
            'normalization_gates': elapsed*(width-1),
            'section_tests': elapsed+1, 'decode_work': decode_work}


def canonical_membership(state, removed=None, max_return_steps=100000):
    """Return canonical/noncanonical, or undecided when the search is capped.

    Query-side cycle closure proves rejection without building the root
    orbit. All return powers are still explicitly charged. Worst-case
    subexponential running time is not established.
    """
    state = tuple(state)
    if not is_catalan(state):
        raise ValueError('nonempty Catalan state required')
    if type(max_return_steps) is not int or max_return_steps < 0:
        raise ValueError('nonnegative integer return budget required')
    width = len(state)
    if width <= 3:
        current, elapsed = list(state), 0
        while current[0] != width:
            _advance(current)
            elapsed += 1
            assert elapsed < catalan_number(width)
        return {'status': 'canonical', 'reason': 'small_domain',
                'width': width, 'elapsed_to_root': elapsed,
                'total_gates': elapsed*(width-1), 'return_steps': 0}
    if not root_patterns(state):
        return {'status': 'noncanonical', 'reason': 'known_root_colors',
                'width': width, 'total_gates': 0, 'return_steps': 0}
    if removed is None:
        removed = max(r for r in CANONICAL_FAMILIES if r < width)
    normalized = normalize_to_section(state, removed)
    work = work_ledger()
    base_gates = normalized['normalization_gates']+normalized['decode_work']['gate_evaluations']
    common = {'width': width, 'removed': removed, 'normalization': normalized,
              'return_work': work}
    if normalized['status'] == 'outside_suspension':
        return {**common, 'status': 'noncanonical', 'reason': 'misses_certified_section',
                'total_gates': base_gates, 'return_steps': 0}
    initial = current = normalized['reduced_state']
    root = (width-removed,)+(0,)*(width-removed-1)
    family, elapsed, steps = CANONICAL_FAMILIES[removed], 0, 0
    while True:
        if current == root:
            result = {'status': 'canonical', 'reason': 'reaches_root',
                      'elapsed_to_root': normalized['normalization_sweeps']+elapsed}
            break
        if steps and current == initial:
            result = {'status': 'noncanonical', 'reason': 'other_return_cycle',
                      'query_cycle_period': elapsed}
            break
        if steps >= max_return_steps:
            result = {'status': 'undecided', 'reason': 'return_budget'}
            break
        current, duration = family.step(current, work)
        elapsed += duration
        steps += 1
    return {**common, **result, 'return_steps': steps,
            'total_gates': base_gates+work['gate_evaluations']}


@dataclass
class MembershipIndex:
    width: int
    removed: int
    members: frozenset
    period: int
    construction_work: dict

    def query(self, state):
        if len(state) != self.width:
            raise ValueError('query width differs from the constructed index')
        normalized = normalize_to_section(state, self.removed)
        member = (normalized['status'] == 'in_suspension'
                  and normalized['reduced_state'] in self.members)
        return {'status': 'canonical' if member else 'noncanonical',
                'normalization': normalized,
                'query_gates': normalized['normalization_gates']
                               +normalized['decode_work']['gate_evaluations'],
                'preprocessing_is_supplied': True}


def build_membership_index(width, removed=None, max_return_steps=100000):
    """Store only root section states; charge their entire orbit construction.

    A budget result is not a completed index and cannot certify membership.
    """
    if type(width) is not int or width < 3:
        raise ValueError('integer width at least three required')
    if removed is None:
        removed = max(r for r in CANONICAL_FAMILIES if r < width)
    if (removed not in CANONICAL_FAMILIES or width <= removed
            or type(max_return_steps) is not int or max_return_steps < 1):
        raise ValueError('certified smaller reduction and positive return budget required')
    root = current = (width-removed,)+(0,)*(width-removed-1)
    members, period, work = set(), 0, work_ledger()
    for _ in range(max_return_steps):
        members.add(current)
        current, duration = CANONICAL_FAMILIES[removed].step(current, work)
        period += duration
        if current == root:
            return MembershipIndex(width, removed, frozenset(members), period, work)
    return {'status': 'return_budget', 'stored_section_states': len(members),
            'construction_work': work}
