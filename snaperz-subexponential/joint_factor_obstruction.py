"""Exact finite controls for shared A / EP factors.

The all-width result is a mathematical consequence of joint transitivity
and a singleton readout. The routines below enumerate supplied finite
permutations; they are diagnostics, not subexponential constructors.
"""

from collections import Counter
from math import gcd

from snaperz import catalan_number


def validate_permutations(permutations, size):
    if size < 1 or not permutations:
        raise ValueError('a nonempty finite domain and generators are required')
    expected = set(range(size))
    if any(len(p) != size or set(p) != expected for p in permutations):
        raise ValueError('each generator must be a permutation of the domain')


def factor_statistics(permutations, labels, observation=None):
    """Check autonomous updates and optional exact readout on a finite table."""
    size = len(labels)
    validate_permutations(permutations, size)
    if observation is not None and len(observation) != size:
        raise ValueError('one observation per input state required')
    classes = Counter(labels)
    transitions = []
    for permutation in permutations:
        update = {}
        for i, label in enumerate(labels):
            target = labels[permutation[i]]
            if label in update and update[label] != target:
                raise ValueError('an update is not determined by its factor state')
            update[label] = target
        assert set(update.values()) == set(classes)
        transitions.append(update)
    if observation is not None:
        output = {}
        for label, value in zip(labels, observation):
            if label in output and output[label] != value:
                raise ValueError('readout is not determined by its factor state')
            output[label] = value
    reached, pending = {0}, [0]
    while pending:
        at = pending.pop()
        for permutation in permutations:
            after = permutation[at]
            if after not in reached:
                reached.add(after)
                pending.append(after)
    transitive = len(reached) == size
    if transitive:
        assert len(set(classes.values())) == 1
    return {'input_states': size, 'factor_states': len(classes),
            'generator_count': len(permutations), 'jointly_transitive': transitive,
            'fibre_size_counts': dict(sorted(Counter(classes.values()).items()))}


def observable_factor(permutations, observation):
    """Coarsest shared autonomous factor retaining a supplied observation.

    Refinement compares all one-generator extensions until stable, so it
    covers every finite word in the supplied generators. It enumerates
    the full input tables, and all refinement rows are charged.
    """
    size = len(observation)
    validate_permutations(permutations, size)
    values = {}
    labels = [values.setdefault(value, len(values)) for value in observation]
    classes, rounds = len(values), 0
    while True:
        table = {}
        signatures = [(labels[i],)+tuple(labels[p[i]] for p in permutations)
                      for i in range(size)]
        refined = [table.setdefault(value, len(table)) for value in signatures]
        rounds += 1
        labels = refined
        if len(table) == classes:
            break
        classes = len(table)
    statistics = factor_statistics(permutations, labels, observation)
    return labels, {**statistics, 'refinement_rounds': rounds,
                    'refinement_rows': size*rounds,
                    'successor_label_reads': size*rounds*len(permutations),
                    'table_construction_is_supplied': True}


def membership_factor_bound(width, accepted_states):
    """Uniform fibres divide both the whole domain and a retained level set."""
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    size = catalan_number(width)
    if type(accepted_states) is not int or not 1 <= accepted_states <= size:
        raise ValueError('a nonempty level-set size within the domain is required')
    divisor = gcd(size, accepted_states)
    return {'width': width, 'catalan_states': size, 'accepted_states': accepted_states,
            'fibre_size_divides': divisor, 'minimum_factor_states': size//divisor,
            'scope': 'shared autonomous factor of jointly transitive permutations'}


def cyclic_word_period(word):
    """Primitive period of a nonempty supplied cyclic observation word."""
    if not word:
        raise ValueError('nonempty observation word required')
    border = [0]*len(word)
    for i in range(1, len(word)):
        j = border[i-1]
        while j and word[i] != word[j]:
            j = border[j-1]
        if word[i] == word[j]:
            j += 1
        border[i] = j
    period = len(word)-border[-1]
    return period if len(word) % period == 0 else len(word)


def sparse_cyclic_period(length, marked_positions):
    """Period of a binary cyclic word from its supplied marked positions.

    Repeating a primitive cyclic gap block translates exactly the marked
    set. Work is linear in its supplied size, without expanding length.
    This does not construct the marks or the unknown orbit length.
    """
    if type(length) is not int or length < 1:
        raise ValueError('positive integer length required')
    marks = list(marked_positions)
    if (any(type(x) is not int or not 0 <= x < length for x in marks)
            or any(a >= b for a, b in zip(marks, marks[1:]))):
        raise ValueError('strictly increasing marked positions within the word required')
    if not marks:
        return 1
    gaps = [b-a for a, b in zip(marks, marks[1:])]+[length+marks[0]-marks[-1]]
    gap_period = cyclic_word_period(gaps)
    return sum(gaps[:gap_period])
