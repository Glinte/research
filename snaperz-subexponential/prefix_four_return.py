"""All-width first returns to four leading ones, with exact observations.

For a positive suffix u, the induced map is G=E P^7 A^5, conjugate
through E to F_(7,5). The zero-headed suffix component instead has
map (0,z)->(0,A^6 z). Neither formula accelerates a long G orbit.
"""

from collections import Counter
from functools import lru_cache

from arithmetic_return_family import exchange, inverse_sweep
from binary_exchange_inverse import positive_word
from four_cell_dynamics import checked_word, ordinary, section_prefix, section_return
from unimodal_return_kernel import Kernel, certify_kernel


@lru_cache(maxsize=1)
def verify_kernel():
    work = Counter()
    proof = certify_kernel(4, 6, work)
    if proof.get('kernel') != Kernel(4, 6):
        raise AssertionError('four-cell kernel certificate failed')
    return dict(work)


def exchange_counted(word, work):
    local = Counter()
    result = exchange(word, local)
    work['local_gates'] += local.pop('gate_evaluations', 0)
    work.update(local)
    return result


def algebraic_endpoint(suffix, work=None):
    """Independent endpoint/clock formula, with every fixed power charged."""
    u = checked_word(suffix)
    verify_kernel()
    work = Counter() if work is None else work
    if not u:
        return (1,)*4, 6
    if u[0] == 0:
        z = u[1:]
        for _ in range(6):
            z = ordinary(z, work)
        return (1,)*4+(0,)+z, 6
    v = u
    for _ in range(5):
        v = ordinary(v, work)
    duration = v[0]+12
    z = v[1:]
    for _ in range(7):
        z = ordinary(z, work)
    return (1,)*4+exchange_counted((v[0],)+z, work), duration


def first_return(suffix, work=None):
    """Complete positive first-H passage; polynomial in width and log mass."""
    u = checked_word(suffix)
    verify_kernel()
    work = Counter() if work is None else work
    steps = 4 if u and u[0] else 2
    z, elapsed, visits = (1, 1, 1)+u, 0, 0
    for step in range(steps):
        if step and z[:3] == (1, 1, 1):
            raise AssertionError('premature first-H return')
        if step and z[0] == z[2] == z[-1] == 1:
            raise AssertionError('Q visit outside H')
        visits += section_prefix(z, z[0]+1, work)
        z, duration = section_return(z, work)
        elapsed += duration
    if z[:3] != (1, 1, 1):
        raise AssertionError('two-or-four first-H return failed')
    return dict(endpoint=(1,)+z, reduced=z[3:], elapsed=elapsed,
                terminal_visits=visits, terminal_parity=visits % 2,
                head_one_returns=steps)


def zero_section_phase(state, work=None):
    """D_4(v)->(1^4,E(v)) in head(v)+3 sweeps, without replaying them."""
    v = positive_word(state)
    verify_kernel()
    work = Counter() if work is None else work
    z = v[1:]
    for _ in range(3):
        z = inverse_sweep(z)
        work['phase_inverse_sweeps'] += 1
        work['local_gates'] += max(0, len(z)-1)
    source = (v[0]+4,)+(0,)*4+z
    duration, explicit = v[0]+3, min(v[0]+3, len(v)+3)
    current, visits = source, 0
    for time in range(explicit):
        visits += current[-1] == 1
        if time+1 < explicit:
            current = ordinary(current, work)
    visits += int(duration > len(v)+3)
    return dict(source=source, endpoint=(1,)*4+exchange_counted(v, work),
                elapsed=duration, terminal_visits=visits, terminal_parity=visits % 2)


def normalized_return(state, work=None):
    """One F_(7,5) edge, with its exact physical terminal-one readout."""
    from binary_exchange_inverse import inverse_exchange
    v = positive_word(state)
    work = Counter() if work is None else work
    before = zero_section_phase(v, work)
    edge = first_return(before['endpoint'][4:], work)
    target = inverse_exchange(edge['reduced'], work)
    after = zero_section_phase(target, work)
    duration = edge['elapsed']+before['elapsed']-after['elapsed']
    visits = edge['terminal_visits']+before['terminal_visits']-after['terminal_visits']
    if duration != v[0]+12 or visits < 0:
        raise AssertionError('false normalized clock or terminal correction')
    return dict(source=before['source'], endpoint=after['source'], reduced=target,
                elapsed=duration, terminal_visits=visits, terminal_parity=visits % 2)
