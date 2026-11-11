"""A sharp finite obstruction to nonconstant three-periodic terminal runs.

Every width-n trajectory disagrees with every nonconstant period-three
binary word within n+2 observations (including time zero). The erodible
witness constructor attains n+1 matching observations at every width.
"""

from arithmetic_return_family import inverse_sweep
from contact_lattice import contact_row
from ordinary_payload_extensions import compatible_extensions
from scalar_counter import _advance


THREE_WORDS = tuple(tuple((mask >> t) & 1 for t in range(3)) for mask in range(1, 7))


def difference(word):
    """Cyclic binary derivative, with the previous-time convention."""
    word = tuple(word)
    if not word or any(type(x) is not int or x not in (0, 1) for x in word):
        raise ValueError('nonempty binary word required')
    return tuple(bit ^ word[t - 1] for t, bit in enumerate(word))


def sharp_witnesses(max_width, work=None):
    """Construct one erodible extremizer at every width <= max_width.

    Uses one inverse sweep and one append per new width. Producing all
    explicit states costs O(max_width**2) gates/coordinates.
    """
    if type(max_width) is not int or max_width < 1:
        raise ValueError('positive integer maximum width required')
    if work is None:
        work = {}

    def charge(name, amount):
        work[name] = work.get(name, 0) + amount

    state = (1,)
    charge('output_coordinates', 1)
    yield state
    for width in range(2, max_width + 1):
        if width % 3 == 2:
            charge('inverse_gates', width - 2)
            state = inverse_sweep(state) + (1,)
        else:
            charge('inverse_gates', width - 1)
            state = inverse_sweep(state + (1,))
        charge('inverse_sweeps', 1)
        charge('output_coordinates', width)
        yield state


def terminal_prefix(state, length, work=None):
    if type(length) is not int or length < 0:
        raise ValueError('nonnegative observation length required')
    current = list(state)
    if not current:
        raise ValueError('nonempty state required')
    result = []
    for t in range(length):
        result.append(current[-1])
        if t + 1 < length:
            _advance(current)
            if work is not None:
                work['forward_sweeps'] = work.get('forward_sweeps', 0) + 1
                work['forward_gates'] = work.get('forward_gates', 0) + len(current) - 1
    return tuple(result)


def matching_length(bits, word):
    if tuple(word) not in THREE_WORDS:
        raise ValueError('a nonconstant binary triple required')
    return next((t for t, bit in enumerate(bits) if bit != word[t % 3]), len(bits))


def erodible_extension_chain(orbit, work=None):
    """Every compatible child of a supplied erodible primitive cycle.

    Ordinary orbit discovery is not included. Complete local validation
    is delegated to the existing extension theorem's implementation.
    """
    current = tuple(tuple(state) for state in orbit)
    chain = []
    for depth in range(4):
        profile = compatible_extensions(current, work)
        n = profile['width']
        contacts = 0
        for state in current:
            contacts |= contact_row(state)
            if work is not None:
                work['contact_coordinates'] = work.get('contact_coordinates', 0) + n
        if contacts != (1 << n) - 1:
            raise ValueError('an erodible supplied cycle is required')
        assert profile['gap'] == 0 and not profile['isolated']
        assert not profile['profile']['persistent']
        assert len(profile['active']) <= 1
        if not profile['active']:
            return tuple(chain)
        if depth == 2:
            raise AssertionError('erodible two-extension bound violated')
        current = profile['active'][0]
        chain.append(current)
    raise AssertionError('unreachable extension depth')
