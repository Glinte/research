"""Ordinary first-return and binary-parameter checks for all compiled reset rules."""

from collections import Counter
import hashlib
import json
from pathlib import Path

from five_cell_audit import reference_sweep, require
from four_cell_dynamics import section_prefix, section_return
from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_reset_rules import compiled_rules, first_return


def boundary(state):
    return state[0] == state[1] == state[3] == state[6] == 1


def ordinary_return(b, a, c, work=None):
    state = (1, 1, b, 1, a, c, 1)
    elapsed = visits = returns = 0
    work = Counter() if work is None else work
    while elapsed == 0 or not boundary(state):
        visits += state[-1] == 1
        state = reference_sweep(state, work)
        elapsed += 1
        returns += state[0] == 1
        require(elapsed <= 100000, 'independent first-Q-return replay cap')
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)


def arithmetic_return(b, a, c, work=None):
    """Differential control: numeric drift execution, without the compiled table."""
    z, mass = (1, b, 1, a, c, 1), b + a + c + 4
    elapsed = visits = returns = 0
    work = Counter() if work is None else work
    for operation in range(256):
        if operation and boundary((1,) + z):
            work['operations'] = operation
            return dict(endpoint=(1,) + z, elapsed=elapsed, terminal_visits=visits, head_one_returns=returns)
        if z[0] == z[2] == 1 and (z[1] == 2 or z[1] >= 6) and z[3] >= 2 and z[4] >= 4 and z[5] >= 4:
            repeats, residue = divmod(z[5], 4)
            z = (1, z[1] + 4 * repeats, 1, z[3], z[4], residue)
            elapsed += repeats * (mass + 8)
            visits += 5 * repeats - int(residue <= 1)
            returns += 8 * repeats
            work['wide_jumps'] += 1
        elif z[0] == z[2] == 1 and z[1] >= 3 and z[3] >= 8 and z[4] == 2 and z[5] >= 2:
            repeats = z[5] - 1
            elapsed += repeats * (mass + 8)
            visits += 8 * repeats + int(z[1] == 3) - 1
            returns += 6 * repeats
            z = (1, z[1] + repeats, 1, z[3], 2, 1)
            work['thin_jumps'] += 1
        else:
            visits += section_prefix(z, z[0] + 1, work)
            z, duration = section_return(z, work)
            elapsed += duration
            returns += 1
            work['explicit_T_steps'] += 1
    raise AssertionError('numeric differential control exceeded operation cap')


def audit():
    rules, construction = compiled_rules()
    reference, covered, cases = Counter(), set(), 0
    for b in range(18, 34):
        for a in (4, 5, 6):
            for c in range(19, 35):
                answer = first_return(b, a, c)
                require(answer == ordinary_return(b, a, c, reference), 'ordinary first-return comparison')
                covered.update(i for i, rule in enumerate(rules) if rule.contains(b, a, c))
                cases += 1
    require(len(covered) == len(rules), 'ordinary replay did not exercise every rule')
    binary_work = Counter()
    for rule in rules:
        b, c = (low + 4 * 2**1000 if high is None else low for low, high in rule.bounds)
        work = Counter()
        answer = rule.apply(b, rule.small_a, c)
        require(answer == arithmetic_return(b, rule.small_a, c, work), 'binary numeric-drift differential control')
        binary_work['cases'] += 1
        for key in ('operations', 'explicit_T_steps', 'wide_jumps', 'thin_jumps'):
            binary_work['maximum_' + key] = max(binary_work['maximum_' + key], work[key])
        binary_work['maximum_parameter_bits'] = max(binary_work['maximum_parameter_bits'], b.bit_length(), c.bit_length())
        binary_work['maximum_elapsed_bits'] = max(binary_work['maximum_elapsed_bits'], answer['elapsed'].bit_length())
    directory = Path(__file__).resolve().parent
    files = ('seven_boundary_reset_rules.py', 'seven_boundary_drift_certificate.py',
             'seven_boundary_certificate.py', 'seven_channel_certificate.py',
             'six_return_certificate.py', 'five_cell_certificate.py',
             'four_cell_dynamics.py', 'binary_mass_retiming.py', 'five_cell_audit.py',
             'seven_boundary_reset_audit.py', 'test_seven_boundary_reset_rules.py')
    return dict(source_sha256={name: hashlib.sha256((directory / name).read_bytes()).hexdigest() for name in files},
                rules=len(rules), by_small_a=dict(Counter(rule.small_a for rule in rules)),
                construction=construction, primitive_certificates=verify_drifts(),
                ordinary_replays=cases, rules_exercised=len(covered), reference_work=dict(reference),
                binary_controls=dict(binary_work),
                binary_control_scope='Numeric execution of proved drifts, not ordinary enormous-orbit replay.',
                limitation='Complete first returns on the stated source domain; that domain is not invariant.')


if __name__ == '__main__':
    report = audit()
    destination = Path('results/seven-boundary-reset-rules.json')
    destination.write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({key: report[key] for key in ('rules', 'construction', 'ordinary_replays',
                                                  'rules_exercised', 'reference_work', 'binary_controls')}, indent=2))
