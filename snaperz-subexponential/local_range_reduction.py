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


def conservation_witness(window, density, *, modulus=None):
    """Find a violating Catalan transition from a non-mass normalized window.

    No orbit or density-table enumeration is used. The returned Catalan
    states are a short prefix followed by a stated number of zeros; their
    full widths can be enormous. Values must use exact integer/rational
    arithmetic, or integers modulo the supplied modulus.

    None means only that the supplied window has the mass normal form,
    not that the density has been verified on its entire infinite domain.
    """
    window = tuple(window)
    if not window or any(type(a) is not int or a < 0 for a in window):
        raise ValueError('nonempty nonnegative integer window required')
    if modulus is not None and (type(modulus) is not int or modulus < 2):
        raise ValueError('modulus must be an integer at least two')
    reduce = (lambda value: value) if modulus is None else (lambda value: value % modulus)
    support, mass = len(window), sum(window)
    work, q_cache, after_cache, defect_cache = Counter(), {}, {}, {}
    work['density_queries'] += 1
    if reduce(density((0,)*support)):
        raise ValueError('vacuum density must be zero')

    def q(word):
        padded = tuple(word)+(0,)*(support-len(word))
        if padded[0] == 0:
            return 0
        if padded not in q_cache:
            value = 0
            for pattern, coefficient in normalized_profile(padded).items():
                value += coefficient*density(pattern)
                work['density_queries'] += 1
            q_cache[padded] = reduce(value)
            work['normalized_density_queries'] += 1
        return q_cache[padded]

    def after(state):
        if state not in after_cache:
            after_cache[state] = sweep(state+(0,))
            work['sweep_evaluations'] += 1
            work['sweep_gates'] += len(state)
        return after_cache[state]

    def charge(state, radius):
        padded = state+(0,)*(radius-1)
        return reduce(sum(q(padded[i:i+radius]) for i in range(len(state))))

    def defect(state, radius):
        key = (state, radius)
        if key not in defect_cache:
            defect_cache[key] = reduce(charge(after(state), radius)-charge(state, radius))
            work['defect_queries'] += 1
        return defect_cache[key]

    def from_difference(prefix, u, v):
        radius = len(prefix)+1
        assert reduce(q(prefix+(u,))-q(prefix+(v,)))
        for step in peel_steps(prefix, u, v):
            work['peel_transfers'] += 1
            work['tail_constructor_gates'] += max(0, radius-3)
            for _, state in step['defect_terms']:
                if defect(state, radius):
                    return state
        raise AssertionError('a nonzero difference must supply a nonzero defect')

    coefficient = q((1,))
    initial_error = reduce(q(window)-coefficient*window[0])
    if not initial_error:
        return None
    trace = []
    for radius in range(2, support+1):
        if reduce(q(window[:radius])-q(window[:radius-1])):
            state = from_difference(window[:radius-1], window[radius-1], 0)
            trace.append({'kind': 'initial_range_difference', 'support': radius,
                          'source': state})
            break
    else:
        radius = 1
        lo, hi = 0, window[0]
        lo_value = 0
        assert reduce(q((hi,))-coefficient*hi)
        while hi-lo > 1:
            middle = (lo+hi)//2
            value = reduce(q((middle,))-coefficient*middle)
            if reduce(value-lo_value):
                hi = middle
            else:
                lo, lo_value = middle, value
            work['unary_bisections'] += 1
        assert lo >= 1
        state = (1, lo)
        assert defect(state, 1)
        trace.append({'kind': 'unary_bisection', 'support': 1, 'source': state})

    while radius < support:
        if defect(state, radius+1):
            radius += 1
            trace.append({'kind': 'retained_defect', 'support': radius, 'source': state})
            continue
        # E_radius differs from E_(radius+1) by the before/after sums
        # of last-coordinate differences. At least one is nonzero.
        found = None
        for word in (state, after(state)):
            padded = word+(0,)*radius
            for i in range(len(word)):
                block = padded[i:i+radius+1]
                if reduce(q(block)-q(block[:-1])):
                    found = block
                    break
            if found is not None:
                break
        assert found is not None
        state = from_difference(found[:-1], found[-1], 0)
        radius += 1
        trace.append({'kind': 'lifted_range_difference', 'support': radius, 'source': state})

    error = defect(state, support)
    finite_mass_bound = mass+support*(support-1)//2
    assert error and sum(state) <= finite_mass_bound and len(state) <= support+1
    head = support+len(state)+2
    root = (head,)+(0,)*(head-1)
    root_error = defect(root, support)

    def compact(prefix, zeros):
        prefix = tuple(prefix)
        while prefix and prefix[-1] == 0:
            prefix, zeros = prefix[:-1], zeros+1
        return {'prefix': prefix, 'trailing_zeros': zeros,
                'width': len(prefix)+zeros}

    if root_error:
        before_word = compact(root, 0)
        after_word = compact(after(root)[:-1], 0)
        catalan_error = root_error
    else:
        state_mass = sum(state)
        before_word = compact((head,)+(0,)*(support+1)+state, state_mass)
        after_word = compact((head-1, 1)+(0,)*support+after(state), state_mass-1)
        catalan_error = error
    assert before_word['width'] == after_word['width']
    assert before_word['width'] <= finite_mass_bound+2*support+3
    return {'support': support, 'input_window': window, 'mass_coefficient': coefficient,
            'normalized_error': initial_error, 'modulus': modulus,
            'finite_word': state, 'finite_word_after': after(state),
            'finite_word_defect': error, 'finite_word_mass_bound': finite_mass_bound,
            'catalan_before': before_word, 'catalan_after': after_word,
            'catalan_defect': catalan_error,
            'catalan_mass_bound': finite_mass_bound+2*support+3,
            'reduction_trace': trace, 'work': dict(work),
            'full_catalan_materializations': 0}
