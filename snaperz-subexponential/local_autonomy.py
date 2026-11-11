"""Automorphism-twisted prefix identities and explicit local-profile collisions."""

from collections import Counter

from local_density import profile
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


def decode_profile(counts, width):
    """Recover a Catalan state from its complete profile when r>=n-1.

    At r=n-1 there are at most two candidates on a valid input profile.
    At r>=n, a window containing the entire mass gives the only candidate.
    This decodes a supplied profile; it does not construct a shorter orbit.
    """
    if type(width) is not int or width < 1 or not counts:
        raise ValueError('positive width and nonempty profile required')
    support = len(next(iter(counts)))
    if support < max(1, width-1):
        raise ValueError('profile support must be at least width-1')
    for word, count in counts.items():
        if (len(word) != support or not any(word)
                or any(type(a) is not int or a < 0 for a in word)
                or type(count) is not int or count < 1):
            raise ValueError('invalid non-vacuum window profile')
    maximum = max(map(sum, counts))
    cores = set()
    for word in counts:
        if sum(word) != maximum:
            continue
        start, end = 0, len(word)
        while start < end and word[start] == 0:
            start += 1
        while end > start and word[end-1] == 0:
            end -= 1
        cores.add(word[start:end])
    if maximum == width:
        candidates = {core+(0,)*(width-len(core)) for core in cores if len(core) <= width}
    elif maximum == width-1 and support == width-1:
        candidates = {core+(0,)*(width-1-len(core))+(1,)
                      for core in cores if len(core) <= width-1}
    else:
        raise ValueError('profile has no possible Catalan maximum-window mass')
    accepted = []
    for state in candidates:
        surplus = 0
        for value in state:
            surplus += value-1
            if surplus < 0:
                break
        else:
            if surplus == 0 and profile(state, support) == counts:
                accepted.append(state)
    if len(accepted) != 1:
        raise ValueError('profile is not the complete profile of a unique Catalan state')
    return accepted[0]
