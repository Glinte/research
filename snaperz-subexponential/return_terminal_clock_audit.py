"""Charge the terminal-cocycle controls and the bounded inner-shield experiment."""

import hashlib
import json
from pathlib import Path

from arithmetic_return_family import CANONICAL_FAMILIES
from canonical69_shared_wait import SOURCE_42
from return_family_certificate import certify
from return_terminal_clock import (ShieldPowers, count, decode_with_potential,
    family_step, first_terminal, ledger)
from scalar_counter import _advance
from snaperz import states


def physical_cycle(width, cap=1000000):
    current = [width]+[0]*(width-1)
    visits = 0
    for period in range(1, cap+1):
        visits += current[-1]
        _advance(current)
        if current[0] == width:
            return dict(period=period, terminal_visits=visits,
                        literal_sweeps=period, literal_gates=period*(width-1))
    raise AssertionError('independent physical cycle exceeded its audit cap')


def excursion_controls():
    powers, work = ShieldPowers(0), ledger()
    checks = corrections = reference_sweeps = reference_gates = 0
    for removed in CANONICAL_FAMILIES:
        for width in range(2, 6):
            for state in states(width):
                target, duration, natural = family_step(state, removed, powers, work)
                initial, before = decode_with_potential(state, removed, work)
                expected, after = decode_with_potential(target, removed, work)
                physical, visits = list(initial), 0
                for offset in range(1, duration+1):
                    visits += physical[-1]
                    _advance(physical)
                    reference_sweeps += 1
                    reference_gates += len(physical)-1
                    if offset < duration:
                        assert not (physical[0] >= removed+1 and
                                    not any(physical[1:removed+1]))
                assert tuple(physical) == expected
                assert visits == natural+before-after
                checks += 1
                corrections += before != after
    return dict(residual_widths=[2, 3, 4, 5], removals=list(CANONICAL_FAMILIES),
                first_return_endpoint_and_integer_count_checks=checks,
                nonzero_coboundary_corrections=corrections, reduced_work=work,
                independent_physical_sweeps=reference_sweeps,
                independent_physical_gates=reference_gates)


def certificate_controls():
    schedules = ((3, 1, 1, []), (5, 0, 1, [1]), (5, 0, 5, [1, 3, 1]),
                 (15, 15, 8, [2, 2, 2, 4, 2, 4, 6, 4, 2, 4, 2, 2, 2]))
    # Only the four necessary induction links are used. The old
    # direct thirteen-cell route is not needed for the observable proof.
    records = []
    for d, q, removed, heads in schedules:
        cert = certify(d, q, removed, heads)
        assert cert['status'] == 'certified'
        assert not cert['open_suffix']['boundary_mismatch_times']
        records.append(cert)
    return records


def first_event_control():
    current = list(SOURCE_42)
    for elapsed in range(1, 1000001):
        _advance(current)
        if current[-1]:
            break
    else:
        raise AssertionError('independent first-event control exhausted its cap')
    records = []
    for maximum in (0, 8):
        result = first_terminal(SOURCE_42, catalogue_width=maximum)
        assert result['first_event'] == elapsed
        assert result['endpoint'] == tuple(current)
        blocks = result.pop('blocks')
        assert all(b['physical_visits'] == 0 for b in blocks[:-1])
        result['catalogue_width'] = maximum
        result['last_block'] = blocks[-1]
        result['block_records_sha256'] = hashlib.sha256(
            json.dumps(blocks, sort_keys=True).encode()).hexdigest()
        work, construction = result['work'], result['catalogue_construction']
        result['total_source_sweeps'] = (work['literal_sweeps']+
                                        work['inverse_sweeps']+construction['sweeps'])
        result['total_source_gates'] = (work['literal_gates']+
                                       work['inverse_gates']+construction['gates'])
        records.append(result)
    baseline, cached = records
    assert baseline['total_source_gates'] == 1853750
    assert cached['total_source_gates'] == 1842302
    assert baseline['work']['literal_sweeps'] == cached['work']['literal_sweeps']
    return dict(input=SOURCE_42, input_clock_supplied=False,
                independent_first_event=elapsed, independent_endpoint=current,
                independent_physical_sweeps=elapsed,
                independent_physical_gates=(len(current)-1)*elapsed,
                variants=records,
                net_gate_saving=baseline['total_source_gates']-cached['total_source_gates'],
                eliminated_forward_sweeps=0,
                runtime_speedup_claimed=False)


def complete_count_controls(here):
    records = []
    for width in range(18, 27):
        result = count(width, catalogue_width=0)
        independent = physical_cycle(width)
        assert result['period'] == independent['period']
        assert result['terminal_visits'] == independent['terminal_visits']
        records.append(dict(result=result, independent_physical=independent))

    prior_path = here/'results/free-word-period-obstruction.json'
    prior = json.loads(prior_path.read_text())
    for name, digest in prior['source_sha256'].items():
        assert hashlib.sha256((here/name).read_bytes()).hexdigest() == digest, name
    large = []
    for saved in prior['canonical_controls']:
        if saved['width'] not in (35, 50):
            continue
        result = count(saved['width'], catalogue_width=8)
        assert result['period'] == saved['literal_period']
        assert result['terminal_visits'] == saved['terminal_visits']
        large.append(dict(result=result, previously_verified_period=saved['literal_period'],
                          previously_verified_visits=saved['terminal_visits'],
                          previously_charged_physical_sweeps=saved['literal_sweeps'],
                          previously_charged_physical_gates=saved['literal_gates'],
                          new_physical_validation_sweeps=0))
    exception = physical_cycle(17)
    assert (exception['period'], exception['terminal_visits']) == (467, 436)
    return dict(small_controls=records, large_controls=large,
                previous_audit='results/free-word-period-obstruction.json',
                previous_audit_sha256=hashlib.sha256(prior_path.read_bytes()).hexdigest(),
                previous_source_hashes_verified=len(prior['source_sha256']),
                excluded_one_cell_control=exception,
                invalid_one_cell_natural_count=435)


def audit():
    here = Path(__file__).resolve().parent
    sources = ('return_terminal_clock.py', 'return_terminal_clock_audit.py',
               'test_return_terminal_clock.py', 'return-terminal-cocycle.md',
               'arithmetic_return_family.py', 'arithmetic-induction-closure.md',
               'return_family_certificate.py', 'prefix_return_induction.py',
               'canonical69_shared_wait.py', 'scalar_counter.py',
               'sixteen_section.py', 'snaperz.py')
    return dict(induction_certificates=certificate_controls(),
                excursion_controls=excursion_controls(),
                hard_first_event=first_event_control(),
                complete_counts=complete_count_controls(here),
                source_sha256={name: hashlib.sha256((here/name).read_bytes()).hexdigest()
                               for name in sources},
                limitations=[
                    'The certified removals have fixed depth; no recursive cost bound follows.',
                    'The small cycle catalogue is constructed from scratch in each variant.',
                    'Lookup, scan, allocation and integer-operation costs are additional.',
                    'Saving prefix gates does not eliminate advancing the larger suffix.',
                    'At least two residual cells are required for this terminal convention.',
                    'No subexponential counter or period growth bound is established.'])


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
