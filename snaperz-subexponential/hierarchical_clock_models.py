"""Fixed-prefix hierarchy bounds; supplied periods are not Snaperz counters."""

from math import prod

from free_word_period import ArithmeticWork, factor_integer
from snaperz import catalan_number


def single_cycle_bound(period, cap=1000000):
    work = ArithmeticWork(cap)
    factors = factor_integer(period, work)
    radices = tuple(q for q, exponent in factors for _ in range(exponent))
    return dict(period=period, period_is_supplied=True,
                prime_factorization=factors,
                minimum_peak_branching=max(radices, default=0),
                minimum_sum_nontrivial_ratios=sum(radices),
                attaining_radices=radices, factorization_work=work.counts,
                canonical_orbit_sweeps=0,
                arithmetic_bit_time_lower_bound=False)


def shared_branch_bound(width):
    if type(width) is not int or width < 2:
        raise ValueError('integer width at least two required')
    return dict(width=width, first_informative_split_at_least=catalan_number(width),
                primitivity_holds=True, canonical_orbit_sweeps=0,
                scope='one nonconstant depth-preserving prefix model for A and P on all C_n',
                arithmetic_bit_time_lower_bound=False)


def validate_radices(radices):
    radices = tuple(radices)
    if any(type(r) is not int or r < 2 for r in radices):
        raise ValueError('integer radices at least two required')
    return radices


def encode_phase(phase, radices):
    """A supplied phase, least significant digit first. No period discovery."""
    radices = validate_radices(radices)
    if type(phase) is not int or not 0 <= phase < prod(radices):
        raise ValueError('phase must lie in the supplied radix range')
    digits = []
    for radix in radices:
        phase, digit = divmod(phase, radix)
        digits.append(digit)
    return tuple(digits)


def increment(digits, radices):
    radices, digits = validate_radices(radices), list(digits)
    if len(digits) != len(radices) or any(
            type(d) is not int or not 0 <= d < r for d, r in zip(digits, radices)):
        raise ValueError('digits must lie in their supplied radices')
    for i, radix in enumerate(radices):
        digits[i] = (digits[i]+1) % radix
        if digits[i]:
            break
    return tuple(digits)


def prefix_period_profile(orbit):
    """Check a supplied finite cycle of distinct equal-length words.

    Reject if its successor is not a function of prefixes at every level.
    Work includes examining every supplied prefix; this is a verifier,
    not a compressed constructor of the orbit.
    """
    orbit = tuple(tuple(word) for word in orbit)
    if not orbit or len(set(orbit)) != len(orbit):
        raise ValueError('a nonempty cycle of distinct words is required')
    depth = len(orbit[0])
    if any(len(word) != depth for word in orbit):
        raise ValueError('all encoded words must have the same depth')
    periods, ratios = [1], []
    for level in range(1, depth+1):
        successor = {}
        for i, word in enumerate(orbit):
            prefix, following = word[:level], orbit[(i+1) % len(orbit)][:level]
            if prefix in successor and successor[prefix] != following:
                raise ValueError('the supplied cycle is not prefix compatible')
            successor[prefix] = following
        period = len(successor)
        assert period % periods[-1] == 0
        ratios.append(period//periods[-1])
        periods.append(period)
    assert periods[-1] == len(orbit)
    return dict(periods=periods, ratios=ratios,
                nontrivial_ratio_sum=sum(r for r in ratios if r > 1),
                checked_prefix_successors=depth*len(orbit),
                supplied_orbit_states=len(orbit))


def check_prefix_updates(encodings, generators):
    """Verify supplied finite codes and permutation tables; report a witness."""
    encodings = tuple(tuple(word) for word in encodings)
    generators = tuple(tuple(g) for g in generators)
    if not encodings or not generators:
        raise ValueError('nonempty code and generator tables required')
    size, depth = len(encodings), len(encodings[0])
    if any(len(word) != depth for word in encodings):
        raise ValueError('codes must have equal depth')
    if any(sorted(g) != list(range(size)) for g in generators):
        raise ValueError('generators must permute the supplied states')
    checks = 0
    for number, action in enumerate(generators):
        for level in range(depth+1):
            successor = {}
            for i, word in enumerate(encodings):
                checks += 1
                prefix, following = word[:level], encodings[action[i]][:level]
                if prefix in successor and successor[prefix][0] != following:
                    return dict(compatible=False, generator=number, level=level,
                                conflicting_states=(successor[prefix][1], i),
                                checked_prefix_successors=checks)
                successor[prefix] = following, i
    children = {}
    for word in encodings:
        for level in range(depth):
            children.setdefault(word[:level], set()).add(word[level])
    return dict(compatible=True, distinct_codes=len(set(encodings)),
                marked_trie_maximum_branching=max(map(len, children.values()), default=0),
                checked_prefix_successors=checks)


def binary_tree_endomorphisms(depth):
    """Exhaustive finite controls, deliberately limited to depths 0..3.

    Every internal input node selects independently the images of its
    two children under the image parent. The choices are four two-bit
    maps, allowing both children to merge. Yield leaf maps as tuples.
    """
    if type(depth) is not int or not 0 <= depth <= 3:
        raise ValueError('exhaustive control supports depths zero through three')
    nodes, leaves = (1 << depth)-1, 1 << depth
    for code in range(4**nodes):
        choices = tuple((code >> (2*i)) & 3 for i in range(nodes))
        output = []
        for leaf in range(leaves):
            node = mapped = 0
            for shift in range(depth-1, -1, -1):
                bit = (leaf >> shift) & 1
                mapped = 2*mapped+((choices[node] >> bit) & 1)
                node = 2*node+1+bit
            output.append(mapped)
        yield tuple(output)
