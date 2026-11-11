"""Independent finite checks for the symbolic bulk entropy construction."""

import json
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from bulk_entropy import (cyclic_word_count, cylinder_probability, encode_ring,
                          law_at_density, local_identity_certificate, renewal_law)


def admitted(h, cyclic):
    n = len(h)
    return all(not (h[i] and h[(i+d) % n]) for i in range(n) for d in (1, 2)
               if cyclic or i+d < n)


def main():
    counts, digest = Counter(), sha256()
    rings = []
    for n in range(1, 17):
        accepted = 0
        for h in product((0, 1), repeat=n):
            counts['binary_ring_candidates'] += 1
            if not admitted(h, True):
                continue
            accepted += 1
            for level in (2, 3, 2 ** 1000 + 1):
                x = encode_ring(h, level)
                y = inverse_sweep(x * 3)[n:2*n]
                assert y == x[1:] + x[:1]
                assert sum(x) == level*n-(level+1)*sum(h)
                counts['encoded_ring_checks'] += 1
                counts['reference_inverse_sweeps'] += 1
                counts['reference_inverse_gates'] += 3*n-1
                digest.update(repr((h, level, y)).encode())
        assert accepted == cyclic_word_count(n)
        rings.append(dict(width=n, states=accepted))

    for alpha in (Fraction(1, 7), Fraction(1, 2), Fraction(4, 5)):
        for n in range(11):
            total = Fraction(0)
            for h in product((0, 1), repeat=n):
                p = cylinder_probability(h, alpha)
                assert (p > 0) == admitted(h, False)
                assert p == sum(cylinder_probability(h+(b,), alpha) for b in (0, 1))
                assert p == sum(cylinder_probability((b,)+h, alpha) for b in (0, 1))
                counts['cylinder_certificates'] += 1
                counts['cylinder_queries'] += 5
                total += p
            assert total == 1
            counts['normalizations'] += 1

    density_inputs = [Fraction(n, d) for d in range(1, 21) for n in range(d+1, 5*d+1)]
    density_inputs += [1+Fraction(1, 10**100), Fraction(10**100), Fraction(10**100+1, 3)]
    for rho in density_inputs:
        law = law_at_density(rho)
        assert law['mean_occupancy'] == rho and 0 < law['alpha'] < 1
        counts['density_certificates'] += 1

    local = local_identity_certificate()
    control = renewal_law(Fraction(1, 2), 3)
    assert control['mean_occupancy'] == 2 and control['mean_flux'] == 0
    sources = ('bulk_entropy.py', 'bulk_entropy_audit.py', 'test_bulk_entropy.py',
               'bulk_stationary.py', 'arithmetic_return_family.py', 'snaperz.py')
    root = Path(__file__).parent
    report = dict(scope='bulk shift subsystem; no geometric-law or critical entropy claim',
                  local_affine_certificate=local, checks=dict(counts), rings=rings,
                  zero_current_control={name: str(control[name]) for name in
                                        ('alpha', 'level', 'mean_occupancy',
                                         'mean_flux', 'entropy_weight')},
                  trajectory_sha256=digest.hexdigest(),
                  source_sha256={name: sha256((root/name).read_bytes()).hexdigest()
                                 for name in sources})
    destination = root/'results/bulk-entropy.json'
    destination.write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(dict(checks=report['checks'], affine_cones=len(local),
                          source_hashes=len(sources), result=str(destination))))


if __name__ == '__main__':
    main()
