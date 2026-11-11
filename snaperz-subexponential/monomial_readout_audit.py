"""Audit monomial-model constraints using already verified canonical periods.

No Snaperz orbit is replayed. The earlier audit and each of its source
hashes are checked before its periods are used as arithmetic inputs.
"""

import hashlib
import json
from pathlib import Path

from monomial_readout_bounds import certificate, positive_prime_control, signed_controls


def main():
    here = Path(__file__).resolve().parent
    prior_name = 'results/rational-readout-obstruction.json'
    prior_bytes = (here / prior_name).read_bytes()
    prior = json.loads(prior_bytes)
    for name, expected in prior['source_sha256'].items():
        if hashlib.sha256((here / name).read_bytes()).hexdigest() != expected:
            raise ValueError(f'prior canonical audit source hash changed: {name}')
    rows = []
    for row in prior['canonical_controls']:
        direct = row['direct_counter']
        assert direct['status'] == 'verified'
        rows.append(dict(width=row['width'], supplied_period=direct['period'],
                         constraints=certificate(direct['period'])))
    positive = [positive_prime_control(q) for q in (3, 5, 7)]
    signed = signed_controls()
    sources = ('monomial_readout_bounds.py', 'monomial_readout_audit.py',
               'test_monomial_readout_bounds.py', 'monomial-readout-obstruction.md',
               'rational_readout_bounds.py', 'rational-readout-obstruction.md',
               'linear_orbit_obstruction.py', prior_name)
    result = dict(
        scope='Necessary real monomial-model dimensions for an exact recurring rational marker; not a counting algorithm.',
        canonical_period_source=dict(path=prior_name,
                                     sha256=hashlib.sha256(prior_bytes).hexdigest(),
                                     verified_source_files=len(prior['source_sha256']),
                                     earlier_paid_snaperz_sweeps=prior['total_direct_sweeps'],
                                     earlier_paid_snaperz_gates=prior['total_direct_gate_evaluations']),
        new_snaperz_sweeps=0,
        canonical_supplied_period_controls=rows,
        sharp_positive_controls=positive,
        signed_controls=signed,
        new_literal_monomial_steps=sum(row['literal_steps'] for row in positive + signed),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
