"""Exact information-loss witnesses for prefix-plus-suffix observations.

With at least three hidden cells, low-surplus observed prefixes cannot
retain any suffix information in an exact autonomous factor. See the
inductive proof in boundary-window-obstruction.md. No long orbit is used
to construct the forcing pairs or the all-width cardinality obstruction.
"""

from arithmetic_return_family import CANONICAL_FAMILIES
from snaperz import catalan_number, sweep
from suffix_factor_obstruction import suffix_valid


def prefix_valid(word):
    mass = 0
    for length, value in enumerate(word, 1):
        if type(value) is not int or value < 0:
            return False
        mass += value
        if mass < length:
            return False
    return True


def boundary_forcing_pair(prefix, tail, hidden, original_hidden=None):
    """Raise the first visible tail cell, preserving both output windows.

    During induction the ignored suffix cells join the hidden block.
    original_hidden retains the original low-prefix-surplus restriction.
    """
    prefix, tail = tuple(prefix), tuple(tail)
    if original_hidden is None:
        original_hidden = hidden
    if (type(hidden) is not int or type(original_hidden) is not int
            or original_hidden < 3 or hidden < original_hidden
            or not prefix_valid(prefix) or not tail or not suffix_valid(tail)):
        raise ValueError('admissible prefix/tail and a hidden block of at least three cells required')
    surplus, deficit = sum(prefix)-len(prefix), len(tail)-sum(tail)
    if not 0 <= surplus <= original_hidden-2 or deficit < 1:
        raise ValueError('low prefix surplus and positive tail deficit required')
    filler = (0,)*surplus+(1,)*(hidden-2-surplus)
    common = prefix+filler
    # The common prefix is balanced Catalan, so its terminal carrier is
    # zero or one. Two remaining hidden occupancies steer it to 2 or 0.
    carrier = sweep(common)[-1]
    assert carrier in (0, 1)
    if carrier == 0:
        first, second = (deficit+1, 1), (1, deficit)
    else:
        first, second = (deficit, 2), (deficit+1, 0)
    raised = (tail[0]+1,)+tail[1:]
    return {'first': common+first+tail, 'second': common+second+raised,
            'prefix': prefix, 'tail': tail, 'raised_tail': raised,
            'common_balanced_prefix': common, 'carrier': carrier,
            'prefix_surplus': surplus, 'tail_deficit': deficit,
            'hidden': hidden, 'original_hidden': original_hidden,
            'construction_sweeps': 1, 'construction_gates': max(0, len(common)-1)}


def membership_obstruction(prefix_width):
    """An all-larger-width certificate, using existing suspension bounds.

    Return None if this particular comparison supplies no certificate.
    No conclusion about other methods follows from None.
    """
    if type(prefix_width) is not int or prefix_width < 0:
        raise ValueError('nonnegative integer prefix width required')
    candidates = []
    for removed, family in CANONICAL_FAMILIES.items():
        difference, multiplier = removed-prefix_width, family.constant+3
        if difference < 1 or 4**difference <= multiplier:
            continue
        residual = 1
        # The product C_(m+d)/C_m increases to 4^d, so this terminates.
        while catalan_number(residual+difference) <= multiplier*catalan_number(residual):
            residual += 1
        width = removed+residual
        candidates.append({'prefix_width': prefix_width, 'all_widths_from': width,
                           'removed': removed, 'residual': residual,
                           'catalan_index_difference': difference,
                           'suspension_constant': family.constant,
                           'ratio_multiplier': multiplier,
                           'forced_states_at_threshold': catalan_number(width-prefix_width),
                           'suspension_upper_at_threshold': catalan_number(residual+1)
                                                           +(family.constant-1)*catalan_number(residual),
                           'relaxed_upper_at_threshold': multiplier*catalan_number(residual)})
    return min(candidates, key=lambda row: (row['all_widths_from'], row['removed'])) if candidates else None


def autonomous_congruence(inputs, successors, prefix_width, suffix_width):
    """Finite diagnostic: finest autonomous factor through supplied windows.

    Initial equal observations are identified. Closing those equalities
    under the permutation enforces a well-defined deterministic factor.
    The full state table is supplied and its enumeration is not hidden.
    """
    parent = list(range(len(inputs)))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    observed, pending, unions = {}, [], 0
    for i, state in enumerate(inputs):
        key = (state[:prefix_width], state[-suffix_width:] if suffix_width else ())
        if key in observed:
            pending.append((observed[key], i))
        else:
            observed[key] = i
    initial_pairs = len(pending)
    while pending:
        a, b = pending.pop()
        x, y = find(a), find(b)
        if x != y:
            parent[x] = y
            unions += 1
            pending.append((successors[a], successors[b]))
    labels = [find(i) for i in range(len(inputs))]
    following = {}
    for i, label in enumerate(labels):
        target = labels[successors[i]]
        if label in following:
            assert following[label] == target
        following[label] = target
    assert set(following) == set(following.values())
    return labels, {'observations': len(observed), 'factor_states': len(following),
                    'initial_equality_pairs': initial_pairs, 'successful_unions': unions,
                    'pending_pairs_processed': initial_pairs+unions}
