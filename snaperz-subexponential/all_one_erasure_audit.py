"""Reproduce all-width certificates and charge separate literal validation."""

from dataclasses import asdict
from hashlib import sha256
import json
from pathlib import Path

from all_one_erasure import discover, verify
from scalar_counter import _advance


def literal_step(state, ledger):
    if not state:
        return state
    ledger['sweeps'] += 1
    ledger['gates'] += len(state) - 1
    state = list(state)
    _advance(state)
    if state[-1] == 1:
        state.pop()
    return tuple(state)


def finish(state, cap):
    ledger = {'sweeps': 0, 'gates': 0}
    while state and ledger['sweeps'] < cap:
        state = literal_step(state, ledger)
    return {'status': 'empty' if not state else 'incomplete',
            'erasure_time': ledger['sweeps'] if not state else None,
            'remaining_state': state, 'work': ledger}


def audit():
    times = (1, 3, 9, 23, 475)
    certificates = {t: discover(t, 128) for t in times}
    records = []
    for time, certificate in certificates.items():
        dispatches = verify(certificate)
        rule = certificate.rounding_rule()
        assert rule is not None
        records.append({'certificate': certificate.record(), 'rule': asdict(rule),
                        'first_nonempty_plateau': rule.plateau_start,
                        'verification_layer_dispatches': dispatches,
                        'verification_binary_transitions_upper_bound': 2 * dispatches})

    ledger = {'sweeps': 0, 'gates': 0}
    comparisons = 0
    for width in range(129):
        state = (1,) * width
        for time in range(1, 476):
            state = literal_step(state, ledger)
            if time in certificates:
                certificate = certificates[time]
                assert certificate.endpoint(width).state(128) == state
                rule = certificate.rounding_rule()
                if width >= rule.start:
                    assert rule.endpoint(width).materialize(128) == state
                comparisons += 1

    first = certificates[23].rounding_rule()
    second = certificates[475].rounding_rule()
    residual16 = finish(first.block, 1000)
    residual32 = finish(second.prefix, 3000)
    assert residual16['erasure_time'] == 428
    assert residual32['erasure_time'] == 1848
    # Independent full trajectories at the two block starts.
    source16, source32 = finish((1,) * 16, 1000), finish((1,) * 32, 3000)
    assert source16['erasure_time'] == first.time + residual16['erasure_time'] == 451
    assert source32['erasure_time'] == second.time + residual32['erasure_time'] == 2323

    width = 10**100 + 17
    endpoint = second.endpoint(width)
    assert certificates[475].endpoint(width).width == endpoint.width
    assert width - endpoint.width == 25
    huge = {'input_width': str(width), 'time': second.time,
            'endpoint_width': str(endpoint.width), 'prefix': endpoint.prefix,
            'block': endpoint.block, 'copies': str(endpoint.copies),
            'stored_coordinates': len(endpoint.prefix) + len(endpoint.block),
            'erased_coordinates': width - endpoint.width,
            'materialized': False,
            'query_work': 'one integer division by 32, arithmetic and constant-size words; certificate construction charged above'}

    files = ('all_one_erasure.py', 'all_one_erasure_audit.py',
             'test_all_one_erasure.py', 'binary_sweep_transducer.py',
             'scalar_counter.py')
    hashes = {name: sha256(Path(__file__).with_name(name).read_bytes()).hexdigest()
              for name in files}
    return {'theorem': 'H(O_n)=H(O_(32 floor(n/32))) for every n>=32',
            'status': 'all-width finite-certificate theorem; full canonical counter remains open',
            'certificates': records,
            'construction_totals': {
                key: sum(asdict(c.work)[key] for c in certificates.values())
                for key in asdict(certificates[1].work)},
            'literal_endpoint_validation': {'widths': [0, 128],
                                            'endpoint_comparisons': comparisons,
                                            'work': ledger},
            'erasure_controls': {'D_residual': residual16, 'X_residual': residual32,
                                 'O16': source16, 'O32': source32},
            'huge_width': huge, 'source_sha256': hashes,
            'limitations': [
                'no proof of the stronger all-scale dyadic plateau law',
                'no fast construction of later coalescence times',
                'no conversion of erasure time to ordinary period or physical pulse count']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
