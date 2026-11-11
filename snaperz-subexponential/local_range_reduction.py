"""Exact support reduction for arbitrary uniform additive local densities.

A certificate expresses a last-coordinate difference of the normalized
density as an integer combination of genuine full-sweep defects. No
occupancy cutoff or fitted nullspace enters the identity.
"""

from collections import Counter

from local_density import profile
from snaperz import sweep


def add_scaled(target, source, coefficient=1):
    for word, value in source.items():
        target[word] += coefficient*value


def clean(vector):
    return {word: coefficient for word, coefficient in vector.items() if coefficient}


def normalized_profile(word):
    """Coefficients of q(w)=Q_h(w)-Q_h(w[1:]), with support len(w)."""
    support = len(word)
    if support < 1:
        raise ValueError('nonempty window required')
    result = Counter(profile(word, support))
    add_scaled(result, profile(word[1:], support), -1)
    return clean(result)


def defect_profile(state, support):
    after = sweep(tuple(state)+(0,))
    result = Counter(profile(after, support))
    add_scaled(result, profile(state, support), -1)
    return clean(result)


def peel_steps(prefix, first_value, second_value):
    """Yield the four-defect transfer until the tail mass runs out.

    Each reset transfers one unit from the tail into the first prefix
    cell and adds a leading zero to that tail. Both compared rightmost
    values increase by one. A nonreset ends the dependence immediately.
    There are at most len(prefix) steps, independently of occupancies.
    """
    prefix = tuple(prefix)
    if not prefix or any(type(a) is not int or a < 0
                         for a in prefix+(first_value, second_value)):
        raise ValueError('nonempty nonnegative integer prefix and values required')
    if prefix[0] == 0 or first_value == second_value:
        return
    tail_mass = sum(prefix[1:])
    for step in range(min(tail_mass, len(prefix)-1)+1):
        head, tail = prefix[0], prefix[1:]
        u, v = first_value+step, second_value+step
        # Sweep only the internal gates of the tail; the final carry is
        # the value presented to the variable coordinate in the last gate.
        internal = sweep(tail) if tail else ()
        carry = internal[-1] if internal else None
        following = (head+1, 0)+internal[:-1] if carry == 1 else None
        terms = ((1, tail+(u,)), (-1, tail+(v,)),
                 (-1, (1,)+prefix+(u,)), (1, (1,)+prefix+(v,)))
        yield {'prefix': prefix, 'right_values': (u, v), 'carry': carry,
               'next_prefix': following, 'defect_terms': terms}
        if following is None:
            return
        assert sum(following) == sum(prefix)
        assert sum(following[1:]) == sum(tail)-1
        old_zeros = next((i for i, value in enumerate(tail) if value), len(tail))
        assert following[1:2+old_zeros] == (0,)*(old_zeros+1)
        prefix = following
    raise AssertionError('a resetting carry cannot survive after the tail becomes zero')


def peel_certificate(prefix, first_value, second_value):
    """Construct and formally verify a range-reduction identity."""
    prefix = tuple(prefix)
    steps = list(peel_steps(prefix, first_value, second_value))
    support = len(prefix)+1
    target = Counter(normalized_profile(prefix+(first_value,)))
    add_scaled(target, normalized_profile(prefix+(second_value,)), -1)
    proof, gates, maximum_mass = Counter(), 0, 0
    for step in steps:
        for sign, before in step['defect_terms']:
            add_scaled(proof, defect_profile(before, support), sign)
            gates += len(before)
            maximum_mass = max(maximum_mass, sum(before))
    assert clean(target) == clean(proof)
    bound = (1+sum(prefix)+max(first_value, second_value)
             +min(sum(prefix[1:]), len(prefix)-1))
    assert maximum_mass <= bound
    return {'support': support, 'prefix': prefix, 'right_values': (first_value, second_value),
            'steps': steps, 'target_coefficients': clean(target),
            'maximum_probe_mass': maximum_mass, 'probe_mass_bound': bound,
            'defect_terms': 4*len(steps), 'scalar_verification_gates': gates,
            'tail_constructor_gates': len(steps)*max(0, support-3)}


def catalan_lift(state, support):
    """Two Catalan sources whose defect difference is the finite-word defect."""
    state = tuple(state)
    head = support+len(state)+2
    return ((head,)+(0,)*(support+1)+state+(0,)*sum(state),
            (head,)+(0,)*(head-1))


def evaluate(vector, density):
    return sum(coefficient*density(word) for word, coefficient in vector.items())


def last_coordinate_witness(prefix, first_value, second_value, density):
    """Return an actual Catalan violation when this normalized difference is nonzero.

    Exact integer or rational arithmetic is expected. This routine checks
    one supplied difference; it is not a complete search through an
    arbitrary density's infinite table.
    """
    certificate = peel_certificate(prefix, first_value, second_value)
    support = certificate['support']
    difference = evaluate(certificate['target_coefficients'], density)
    if difference == 0:
        return None
    for step in certificate['steps']:
        for _, state in step['defect_terms']:
            if evaluate(defect_profile(state, support), density) == 0:
                continue
            embedded, root = catalan_lift(state, support)
            for source in (embedded, root):
                error = evaluate(defect_profile(source, support), density)
                if error:
                    return {'support': support, 'normalized_difference': difference,
                            'before': source, 'after': sweep(source), 'defect': error,
                            'mass_bound': certificate['probe_mass_bound']+2*support+3,
                            'peel_steps': len(certificate['steps'])}
            raise AssertionError('the separated Catalan lift must retain a nonzero defect')
    raise AssertionError('the formal identity must supply a nonzero sweep defect')
