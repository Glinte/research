"""Automorphism-twisted prefix identities and explicit local-profile collisions."""

from collections import Counter

from local_range_reduction import peel_steps
from snaperz import sweep


def anchored_profile(state, support):
    """Coefficient vector for a normalized density q(0,...)=0."""
    state = tuple(state)
    padded = state+(0,)*(support-1)
    return Counter(padded[i:i+support] for i, value in enumerate(state) if value)


def twisted_peel_certificate(prefix, u, v):
    """Check T^k D as a sum of T-shifted twisted sweep defects.

    T is formal: a key (word,j) means T^j q(word). The certificate is
    valid for every additive endomorphism T. Injectivity of T is needed
    to deduce D=0 when every twisted defect vanishes.
    """
    prefix = tuple(prefix)
    support = len(prefix)+1
    steps = list(peel_steps(prefix, u, v))
    count = len(steps)
    target, proof = Counter(), Counter()
    if prefix[0]:
        target[(prefix+(u,), count)] += 1
        target[(prefix+(v,), count)] -= 1
    gates = 0
    for j, step in enumerate(steps):
        exponent = count-1-j
        for sign, source in step['defect_terms']:
            for word, multiplicity in anchored_profile(sweep(source+(0,)), support).items():
                proof[(word, exponent)] += sign*multiplicity
            for word, multiplicity in anchored_profile(source, support).items():
                proof[(word, exponent+1)] -= sign*multiplicity
            gates += len(source)
    target = {key: value for key, value in target.items() if value}
    proof = {key: value for key, value in proof.items() if value}
    assert target == proof
    return {'support': support, 'prefix': prefix, 'right_values': (u, v),
            'transfers': count, 'steps': steps, 'target': target,
            'scalar_verification_gates': gates}


def profile_collision(width, support):
    """Two Catalan inputs with equal r-window profiles and unequal successors.

    Covers every 1<=r<=n-2. Endpoints are direct formulas, with O(n)
    output-coordinate work and no source sweeps. Verification is separate.
    """
    if (type(width) is not int or type(support) is not int
            or support < 1 or width < support+2):
        raise ValueError('positive support and width at least support+2 required')
    x = (width-1,)+(0,)*support+(1,)+(0,)*(width-support-2)
    y = (width-1,)+(0,)*(support-1)+(1,)+(0,)*(width-support-1)
    if support == 1:
        ax = (width-2, 2)+(0,)*(width-2)
        ay = (width-2, 1, 1)+(0,)*(width-3)
        distinguishing = (2,)
    elif support == 2:
        ax = (width-2, 1, 0, 1)+(0,)*(width-4)
        ay = (width-2, 2)+(0,)*(width-2)
        distinguishing = (2, 0)
    else:
        ax = (width-2, 1)+(0,)*(support-1)+(1,)+(0,)*(width-support-2)
        ay = (width-2, 1)+(0,)*(support-2)+(1,)+(0,)*(width-support-1)
        distinguishing = (1,)+(0,)*(support-2)+(1,)
    return {'width': width, 'support': support, 'inputs': (x, y),
            'outputs': (ax, ay), 'distinguishing_window': distinguishing,
            'constructor_source_sweeps': 0, 'output_coordinates': 4*width}
