"""Literal first-return and clock/count transport controls at varying widths."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from arithmetic_return_family import Family
from five_cell_audit import compositions, reference_sweep, require
from prefix_four_return import algebraic_endpoint, first_return, normalized_return, verify_kernel, zero_section_phase
from seven_prefix_four_return import first_return as seven_return


def literal_return(suffix, work=None):
    work = Counter() if work is None else work
    state, elapsed, visits, returns = (1,)*4+tuple(suffix), 0, 0, 0
    while True:
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        if state[:4] == (1,)*4:
            return dict(endpoint=state, reduced=state[4:], elapsed=elapsed, terminal_visits=visits,
                        terminal_parity=visits % 2, head_one_returns=returns)
        require(not (state[0] == state[1] == state[3] == state[-1] == 1), 'no intervening Q visit')
        require(elapsed < 10000, 'literal H-return cap')


def literal_passage(source, elapsed, work, *, zero_section=False):
    state, visits = source, 0
    for time in range(elapsed):
        if time and zero_section:
            require(not (state[0] >= 5 and state[1:5] == (0,)*4), 'first zero-section return')
        visits += state[-1] == 1
        state = reference_sweep(state, work)
    return state, visits


def audit():
    work, reference, algebraic = Counter(), Counter(), Counter()
    controls = Counter()
    corrections = Counter()
    require(first_return((), work) == literal_return((), reference), 'empty suffix')
    for width in range(1, 6):
        for mass in range(9):
            for u in compositions(width, mass):
                edge = first_return(u, work)
                require(edge == literal_return(u, reference), 'all-width first return')
                require((edge['endpoint'], edge['elapsed']) == algebraic_endpoint(u, algebraic), 'algebraic first return')
                controls['first_returns'] += 1
                if width == 3:
                    old = seven_return(*u)
                    require(all(edge[key] == value for key, value in old.items()), 'seven-cell certified table')
                    controls['seven_cell_transports'] += 1
                if not u[0]:
                    continue
                phase = zero_section_phase(u, work)
                endpoint, visits = literal_passage(phase['source'], phase['elapsed'], reference)
                require((endpoint, visits) == (phase['endpoint'], phase['terminal_visits']), 'phase endpoint/count')
                normalized = normalized_return(u, work)
                endpoint, visits = literal_passage(normalized['source'], normalized['elapsed'], reference, zero_section=True)
                require((endpoint, visits) == (normalized['endpoint'], normalized['terminal_visits']), 'normalized physical edge')
                target, clock = Family(7, 5).step(u, algebraic)
                require((normalized['reduced'], normalized['elapsed']) == (target, clock), 'existing F_(7,5) normalization')
                h_edge = first_return(phase['endpoint'][4:], work)
                correction = normalized['terminal_visits']-h_edge['terminal_visits']
                corrections[correction] += 1
                controls['phase_transports'] += 1

    canonical, canonical_reference = [], Counter()
    for n in range(5, 21):
        source = u = (1,)*(n-4)
        elapsed = visits = returns = 0
        while True:
            edge = first_return(u, work)
            elapsed += edge['elapsed']; visits += edge['terminal_visits']; returns += 1
            u = edge['reduced']
            if u == source:
                break
            require(returns < 10000, 'canonical H iteration cap')
        root = state = (n,)+(0,)*(n-1)
        orbit = []
        while not orbit or state != root:
            orbit.append(state)
            state = reference_sweep(state, canonical_reference)
            require(len(orbit) < 100000, 'canonical ordinary replay cap')
        expected_parity = int(len(orbit) % 2 == 0 and orbit[len(orbit)//2][-1] == 1)
        require((elapsed, visits % 2) == (len(orbit), expected_parity), 'canonical count and section parity')
        canonical.append(dict(width=n, period=elapsed, terminal_visits=visits, H_returns=returns))

    binary = []
    for width in (1, 3, 4, 17, 37):
        for zero in (False, True):
            u = tuple((i+1)*2**1000+i for i in range(width))
            if zero:
                u = (0,)+u[1:]
            ledger, independent = Counter(), Counter()
            edge = first_return(u, ledger)
            require((edge['endpoint'], edge['elapsed']) == algebraic_endpoint(u, independent), 'binary endpoint/clock')
            if not zero:
                normalized = normalized_return(u, ledger)
                require((normalized['reduced'], normalized['elapsed']) == Family(7, 5).step(u, independent), 'binary family normalization')
            binary.append(dict(suffix_width=width, zero_head=zero, parameter_bits=max(map(int.bit_length, u)),
                               elapsed_bits=edge['elapsed'].bit_length(), construction=dict(ledger),
                               independent_algebraic_work=dict(independent),
                               evidence='independent algebraic endpoint/clock and family normalization; not an ordinary large-mass replay'))

    directory = Path(__file__).resolve().parent
    files = ('prefix_four_return.py', 'prefix_four_return_audit.py', 'test_prefix_four_return.py',
             'arithmetic_return_family.py', 'binary_exchange_inverse.py', 'four_cell_dynamics.py',
             'binary_mass_retiming.py', 'unimodal_return_kernel.py', 'five_cell_audit.py', 'snaperz.py',
             'seven_prefix_four_return.py', 'seven_boundary_symbolic.py', 'seven_channel_certificate.py',
             'six_return_certificate.py', 'five_cell_certificate.py')
    return dict(source_sha256={name: hashlib.sha256((directory/name).read_bytes()).hexdigest() for name in files},
                kernel_construction=verify_kernel(), controls=dict(controls), construction=dict(work),
                ordinary_reference_work=dict(reference), algebraic_reference_work=dict(algebraic),
                terminal_corrections=dict(sorted(corrections.items())), canonical=canonical,
                canonical_reference_work=dict(canonical_reference), binary_controls=binary,
                limitations=['The positive-head map is conjugate to the existing F_(7,5), not a new fast iteration method.',
                             'Canonical controls traverse every H return and do not prove a subexponential bound.'])


if __name__ == '__main__':
    report = audit()
    Path('results/prefix-four-return.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps({key: report[key] for key in ('kernel_construction', 'controls', 'ordinary_reference_work',
                                                  'terminal_corrections', 'canonical')}, indent=2))
