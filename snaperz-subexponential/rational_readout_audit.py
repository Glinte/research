"""Paid canonical controls for the degree-independent rational-readout theorem."""

import hashlib
import json
from pathlib import Path

from rational_readout_bounds import certificate, scaled_prime_control
from scalar_counter import streaming_count


def main():
    rows = []
    for n in (16, 21, 31, 35, 50):
        direct = streaming_count(n)
        assert direct['status'] == 'verified'
        rows.append(dict(width=n, direct_counter=direct,
                         direct_gate_evaluations=(n - 1) * direct['sweep_evaluations'],
                         rational_readout_constraints=certificate(direct['period'])))
    here = Path(__file__).resolve().parent
    sources = ('rational_readout_bounds.py', 'rational_readout_audit.py',
               'test_rational_readout_bounds.py', 'rational-readout-obstruction.md',
               'linear_orbit_obstruction.py', 'scalar_counter.py')
    result = dict(
        scope='Necessary rational-linear dimensions, with arbitrary rational decoder degree; periods are discovered by paid blockless simulation.',
        canonical_controls=rows,
        sharp_nonperiodic_controls=[scaled_prime_control(q) for q in (3, 5, 7, 11, 17, 31)],
        total_direct_sweeps=sum(r['direct_counter']['sweep_evaluations'] for r in rows),
        total_direct_gate_evaluations=sum(r['direct_gate_evaluations'] for r in rows),
        source_sha256={name: hashlib.sha256((here / name).read_bytes()).hexdigest() for name in sources},
    )
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
