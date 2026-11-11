"""The four-state sweep monoid and dyadic periods of unary cascades.

The monoid certificate is finite and complete for every binary word.
The cascade bounds follow by induction on depth; sampled traces are
controls, not the all-depth proof. No temporal Snaperz period is bounded.
"""

from dataclasses import dataclass
from math import lcm

from binary_sweep_transducer import TRANSITIONS, feed


STATES = ('N', 'T', 'S', 'R')
IDENTITY = tuple(range(4))
LETTERS = {bit: tuple(STATES.index(TRANSITIONS[s][bit][1]) for s in STATES)
           for bit in '01'}


def profile(image):
    """Maximum transient and lcm of cycle lengths of a four-point map."""
    image = tuple(image)
    if len(image) != 4 or any(type(x) is not int or x not in range(4) for x in image):
        raise ValueError('a map on four points is required')
    transient, period = 0, 1
    for start in range(4):
        path, state = {}, start
        while state not in path:
            path[state] = len(path)
            state = image[state]
        transient = max(transient, path[state])
        period = lcm(period, len(path) - path[state])
    return transient, period


def monoid():
    """Enumerate the complete closure, retaining a word for every map."""
    words, queue = {IDENTITY: ''}, [IDENTITY]
    for image in queue:
        for bit in '01':
            following = tuple(LETTERS[bit][x] for x in image)
            if following not in words:
                words[following] = words[image] + bit
                queue.append(following)
    return tuple(dict(image=image, word=words[image],
                      transient=profile(image)[0], period=profile(image)[1])
                 for image in queue)


def verify_monoid(records, work=None):
    """Check reachability, closure, and the two local cycle constraints."""
    if work is None:
        work = {}
    images = set()
    for row in records:
        image, word = tuple(row['image']), row['word']
        if image in images or not isinstance(word, str) or set(word) - {'0', '1'}:
            raise ValueError('duplicate image or invalid witness word')
        actual = tuple(STATES.index(feed(s, word)[0]) for s in STATES)
        work['witness_transitions'] = work.get('witness_transitions', 0) + 4 * len(word)
        if actual != image or profile(image) != (row['transient'], row['period']):
            raise ValueError('incorrect map witness or functional-graph profile')
        mu, period = profile(image)
        if period not in (1, 2) or mu > (3 if period == 1 else 1):
            raise ValueError('the required local cycle constraints fail')
        images.add(image)
    if IDENTITY not in images:
        raise ValueError('identity is missing')
    for image in images:
        for bit in '01':
            following = tuple(LETTERS[bit][x] for x in image)
            work['closure_entries'] = work.get('closure_entries', 0) + 4
            if following not in images:
                raise ValueError('the supplied set is not closed under a letter')
    if len(images) != 63:
        raise ValueError('unexpected size of the complete sweep monoid')
    return True


def bounds(depth, period=None):
    """Upper bounds on a unary walk's preperiod and distinct configurations.

    With a supplied actual period 2^k, use the sharper conditional bound.
    Without one, maximize the joint preperiod-plus-period bound over k.
    """
    if type(depth) is not int or depth < 0:
        raise ValueError('nonnegative integer depth required')
    if period is None:
        return dict(period_divisor=1 << depth,
                    configurations=1 if depth == 0 else 5 * (1 << (depth - 1)) - 1)
    if (type(period) is not int or period < 1 or period & (period - 1)
            or period.bit_length() - 1 > depth):
        raise ValueError('a power-of-two period dividing 2^depth is required')
    k = period.bit_length() - 1
    mu = (3 * (depth - k) + 1) * period - 1
    return dict(preperiod=mu, configurations=mu + period)


class UnaryLimit(Exception):
    """The trace cap conveys no conclusion about a first repeat."""


@dataclass(frozen=True)
class UnaryTrace:
    preperiod: int
    period: int
    emissions: tuple
    loop_configuration: tuple


def trace(word, configuration, max_letters, work=None):
    """Find a first repeat for a supplied repeated binary input word."""
    configuration = tuple(configuration)
    if (not isinstance(word, str) or set(word) - {'0', '1'}
            or any(s not in STATES for s in configuration)):
        raise ValueError('binary word and sweep states required')
    if type(max_letters) is not int or max_letters < 0:
        raise ValueError('nonnegative integer letter cap required')
    if work is None:
        work = {}
    seen, emissions = {configuration: 0}, []
    work['stored_configurations'] = work.get('stored_configurations', 0) + 1
    for index in range(1, max_letters + 1):
        output, after = word, []
        for state in configuration:
            work['layer_dispatches'] = work.get('layer_dispatches', 0) + 1
            work['binary_transitions'] = work.get('binary_transitions', 0) + len(output)
            state, output = feed(state, output)
            after.append(state)
        configuration = tuple(after)
        emissions.append(output)
        if configuration in seen:
            start = seen[configuration]
            return UnaryTrace(start, index - start, tuple(emissions), configuration)
        seen[configuration] = index
        work['stored_configurations'] += 1
    raise UnaryLimit('the supplied trace cap is exhausted')
