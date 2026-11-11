"""Check exchange reductions and expose the literal inner-sweep cost."""

import hashlib
import json
from math import gcd, lcm
from pathlib import Path

from exchange_embedding import PREFIXES, embed, literal_exchange_step, literal_period, recover_count
from snaperz import reference_count, states, sweep


def main():
    here = Path(__file__).resolve().parent
    prior_name = 'results/rational-readout-obstruction.json'
    prior_bytes = (here / prior_name).read_bytes()
    prior = json.loads(prior_bytes)
    for name, expected in prior['source_sha256'].items():
        if hashlib.sha256((here / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'prior period source changed: {name}')

    certificates = []
    for stride, prefix in PREFIXES.items():
        current, trace = (0,) + prefix[1:], []
        for _ in range(stride):
            current = sweep((current[0] + 1,) + current[1:])
            assert current[-1] == 0
            trace.append(current)
        assert current == prefix
        certificates.append(dict(stride=stride, prefix=prefix, outputs=trace,
                                 injection_sweeps=stride, local_gates=stride * (len(prefix) - 1)))

    local = dict(max_source_width=8, cases=0, embedded_injection_sweeps=0,
                 embedded_local_gates=0, source_sweep_calls=0, source_local_gates=0)
    for width in range(9):
        for source in states(width):
            for stride in PREFIXES:
                lifted = embed(source, stride)
                endpoint, trace = literal_exchange_step(lifted, stride)
                expected, reference_trace = source, []
                for _ in range(stride):
                    reference_trace.append(expected[-1] if expected else 0)
                    expected = sweep(expected)
                assert endpoint == embed(expected, stride) and trace == tuple(reference_trace)
                local['cases'] += 1
                local['embedded_injection_sweeps'] += stride
                local['embedded_local_gates'] += stride * (len(lifted) - 1)
                local['source_sweep_calls'] += stride
                local['source_local_gates'] += stride * max(0, width - 1)

    controls = []
    for width in range(1, 19):
        two, three = (literal_period(width, stride) for stride in (2, 3))
        assert two['status'] == three['status'] == 'complete'
        recovered = recover_count(width, two['period'], three['period'], three['terminal_parity'])
        reference = reference_count(width)
        assert recovered == reference
        period = reference['period']
        assert two['period'] == period // gcd(period, 2)
        assert three['period'] == period // gcd(period, 3)
        assert two['injection_sweeps'] + three['injection_sweeps'] >= 2 * period
        controls.append(dict(width=width, recovered=recovered, exchange_two=two, exchange_three=three,
                             source_reference_sweeps=period,
                             source_reference_local_gates=period * (width - 1)))

    inherited = []
    for row in prior['canonical_controls']:
        assert row['direct_counter']['status'] == 'verified'
        period = row['direct_counter']['period']
        two, three = (period // gcd(period, stride) for stride in (2, 3))
        assert lcm(two, three) == period
        inherited.append(dict(width=row['width'], already_known_period=period,
                              theorem_exchange_period_two=two, theorem_exchange_period_three=three,
                              implied_literal_injection_sweeps=2 * two + 3 * three,
                              new_cycle_replays=0,
                              scope='theorem consequence of a saved source period; no exchange period discovery'))

    sources = ('exchange_embedding.py', 'exchange_embedding_audit.py',
               'test_exchange_embedding.py', 'exchange-sweep-embedding.md',
               'arithmetic_return_family.py', 'snaperz.py', prior_name)
    result = dict(
        scope='Constant-overhead reductions only; no fast exchange power or period evaluator.',
        prefix_certificates=certificates, local_identity_checks=local, canonical_controls=controls,
        saved_period_consequences=inherited,
        prior_source=dict(path=prior_name, sha256=hashlib.sha256(prior_bytes).hexdigest(),
                          verified_source_files=len(prior['source_sha256']),
                          earlier_sweeps=prior['total_direct_sweeps'],
                          earlier_local_gates=prior['total_direct_gate_evaluations']),
        new_canonical_exchange_injection_sweeps=sum(
            row['exchange_two']['injection_sweeps'] + row['exchange_three']['injection_sweeps']
            for row in controls),
        new_canonical_exchange_local_gates=sum(
            row['exchange_two']['local_gates'] + row['exchange_three']['local_gates'] for row in controls),
        new_canonical_reference_sweeps=sum(row['source_reference_sweeps'] for row in controls),
        new_canonical_reference_local_gates=sum(row['source_reference_local_gates'] for row in controls),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
