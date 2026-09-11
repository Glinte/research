import random

import pytest

from modular_rank import PrimeSystem
from template_synthesis import ExactSystem


@pytest.mark.parametrize('prime', [2, 3, 65537])
def test_one_sided_certificates_against_exact_integer_systems(prime):
    randomizer = random.Random(481)
    for variables in range(6):
        for _ in range(30):
            modular = PrimeSystem(variables, prime)
            exact = ExactSystem(variables)
            coefficients = ExactSystem(variables)
            for _ in range(randomizer.randrange(1, 12)):
                row = {j: randomizer.randrange(-3, 4) for j in range(variables + 1)}
                modular.add(row)
                exact.add(row)
                coefficients.add({j: value for j, value in row.items() if j < variables})
            if modular.certifies_full_rank():
                assert len(coefficients.pivots) == variables
            if modular.certifies_rational_inconsistency():
                assert exact.inconsistent


def test_modular_contradiction_alone_is_not_rational_contradiction():
    # 2*x=1 has a rational solution and no solution modulo 2.
    system = PrimeSystem(1, 2)
    system.add({0: 2, 1: -1})
    assert system.inconsistent
    assert not system.certifies_rational_inconsistency()
    # A later row may establish full coefficient rank, so processing must
    # continue after the first modular contradiction.
    system.add({0: 1})
    assert system.certifies_rational_inconsistency()
