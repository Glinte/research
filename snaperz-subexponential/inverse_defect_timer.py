"""Exact parity-controlled inverse timers and repeated-root section returns.

See inverse-defect-timers.md. These intervals have linear physical length;
the endpoint constructor still performs charged smaller inverse sweeps.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep


def catalan(state):
    state = tuple(state)
    mass = 0
    for i, a in enumerate(state, 1):
        if type(a) is not int or a < 0:
            raise ValueError('nonnegative integer Catalan coordinates required')
        mass += a
        if mass < i:
            raise ValueError('Catalan prefix inequality failed')
    if mass != len(state):
        raise ValueError('mass must equal width')
    return state


def parameters(m, length):
    if type(m) is not int or m < 0 or type(length) is not int or length < 3:
        raise ValueError('integer m>=0 and timer length>=3 required')


def source(prefix, m, length):
    prefix = catalan(prefix)
    parameters(m, length)
    return prefix + (m + length - 1,) + (0,) * m + (1,) + (0,) * (length - 2)


def clock_certificate(prefix, m, length):
    prefix = catalan(prefix)
    parameters(m, length)
    delta = ((prefix[-1] if prefix else 0) + m) % 2
    record = dict(deficit=delta, timer_width=m + length)
    if delta:
        record.update(status='longer_or_infinite', clock_lower_bound=m + length + 1)
    else:
        record.update(status='complete', clock=m + length, terminal_visits=1, parity=1)
    return record


def _inverse(state, work):
    work['inverse_evaluations'] += 1
    work['inverse_gates'] += max(len(state) - 1, 0)
    return inverse_sweep(state)


def _grow(state, times, work):
    for _ in range(times):
        work['appended_coordinates'] += 1
        work['growth_coordinates_copied'] += len(state) + 1
        state = _inverse(state + (1,), work)
    return state


def normalize(prefix, m, length, work=None):
    """Exact state after m+1 sweeps; the suffix is a root of deficit zero or one."""
    prefix = catalan(prefix)
    certificate = clock_certificate(prefix, m, length)
    if work is None:
        work = Counter()
    v = _grow(prefix, m, work)
    w = _inverse(v, work)
    if certificate['deficit']:
        w = w[:-1] + (w[-1] + 1,)
        work['normalization_coordinates_copied'] += len(w)
    endpoint = w + (length - certificate['deficit'],) + (0,) * (length - 1)
    work['endpoint_coordinates_written'] += len(endpoint)
    return dict(status='normalized', endpoint=endpoint, elapsed=m + 1, prefix=w,
                terminal_visits=0, parity=0, deficit=certificate['deficit'],
                first_event_certificate=certificate)


def evaluate(prefix, m, length, work=None):
    """Return the exact first event on the zero-deficit branch, or only a bound.

    The unresolved branch never returns a putative endpoint or exact clock.
    Call normalize separately if its proved partial endpoint is wanted.
    """
    prefix = catalan(prefix)
    record = clock_certificate(prefix, m, length)
    if record['deficit']:
        return record
    if work is None:
        work = Counter()
    v = _grow(prefix, m, work)
    w = _inverse(v, work)
    w = _grow(w, length - 1, work)
    record['endpoint'] = w + (1,)
    work['endpoint_coordinates_written'] += len(w) + 1
    return record


def recognize(state):
    """Recognize a balanced defect-timer suffix without following its orbit."""
    state = catalan(state)
    if not state or state[-1] != 0:
        return None
    last = len(state) - 1
    while last >= 0 and state[last] == 0:
        last -= 1
    if last < 1 or state[last] != 1:
        return None
    head = last - 1
    while head >= 0 and state[head] == 0:
        head -= 1
    if head < 0 or state[head] != len(state) - head - 1:
        return None
    m, length = last - head - 1, len(state) - last + 1
    prefix = state[:head]
    assert source(prefix, m, length) == state
    return dict(prefix=prefix, m=m, length=length,
                certificate=clock_certificate(prefix, m, length))


def pair_run_clock(pairs, ones):
    if type(pairs) is not int or pairs < 1 or type(ones) is not int or ones < 3:
        raise ValueError('integer pairs>=1 and ones>=3 required')
    return 2 * (2 * pairs + ones) - 1


def pair_run_return(pairs, ones, work=None):
    """First inverse section return from (2,0)^pairs || 1^ones."""
    clock = pair_run_clock(pairs, ones)
    result = evaluate((), 2 * pairs, ones, work)
    result['clock'] = clock
    result['initial_expansion_clock'] = 2 * pairs + ones - 1
    return result
