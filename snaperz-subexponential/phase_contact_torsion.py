"""Native silent products with contact-lattice torsion of orders 3, 4, 8.

The finite component cycles are paid for at construction. The all-width
product theorem and congruences are in phase-contact-torsion.md. These
are nonerodible families, not counterexamples to the erodible conjecture.
"""

from collections import Counter
from dataclasses import dataclass

from contact_lattice import contact_row
from erasure_marginal_clock import natural
from local_score_obstruction import sector
from sixteen_section import is_catalan
from snaperz import sweep


ROOTS = {
    16: (5, 5) + (0,) * 8,
    18: (3, 3, 3, 1) + (0,) * 6,
    20: (3, 3, 3, 1, 0, 2) + (0,) * 6,
}
ORDERS = {16: 3, 18: 4, 20: 8}
HEAD_PHASES = {16: (4, 10, 14), 18: (2, 6, 10, 14), 20: (2, 6, 10, 16)}


@dataclass(frozen=True)
class PhaseContactProduct:
    cycle: tuple
    repeats: int
    construction: dict

    @property
    def period(self):
        return len(self.cycle)

    @property
    def block_width(self):
        return len(self.cycle[0])

    @property
    def phase_blocks(self):
        return self.period // 2

    @property
    def width(self):
        return self.block_width * (self.phase_blocks + self.repeats)

    @property
    def rank(self):
        return self.phase_blocks + 1

    @property
    def torsion_order(self):
        return ORDERS[self.period]

    @property
    def free_rank(self):
        return self.width - self.rank

    def coordinate(self, index, time=0):
        natural(index, 'index')
        if index >= self.width or type(time) is not int:
            raise ValueError('valid coordinate and integer time required')
        block, cell = divmod(index, self.block_width)
        shift = 2 * block if block < self.phase_blocks else 0
        return self.cycle[(time + shift) % self.period][cell]

    def state_at(self, time=0, coordinate_cap=1_000_000):
        natural(coordinate_cap, 'coordinate_cap')
        if self.width > coordinate_cap:
            raise RuntimeError('materialization coordinate cap')
        return tuple(self.coordinate(i, time) for i in range(self.width))

    def head_matrix(self):
        q = self.phase_blocks
        return tuple(tuple(int(self.cycle[(2 * (t + j)) % self.period][0] == 1)
                           for j in range(q)) for t in range(q))

    def congruence_weights(self):
        q = self.phase_blocks
        return ((5, 1) * (q // 2) if self.period == 20 else (1,) * q)

    def reduced_contains(self, heads, endpoint):
        """Membership inside the primitive contact-coordinate subspace.

        Interior zero columns, equal block endpoints, and duplicated head
        columns must be checked separately on a full ambient vector.
        """
        heads = tuple(heads)
        if (len(heads) != self.phase_blocks or type(endpoint) is not int
                or any(type(a) is not int for a in heads)):
            raise ValueError('integer reduced contact coordinates required')
        return sum(a * b for a, b in zip(heads, self.congruence_weights())) % self.torsion_order == 0


def construct(period, repeats=0, sweep_cap=20):
    if type(period) is not int or period not in ROOTS:
        raise ValueError('period must be 16, 18 or 20')
    natural(repeats, 'repeats')
    natural(sweep_cap, 'sweep_cap')
    root = ROOTS[period]
    assert is_catalan(root) and sector(root) == 0
    work, current, cycle = Counter(), root, []
    expected_masks = {1 << (len(root) - 1), 1 | (1 << (len(root) - 1))}
    for t in range(period):
        assert current not in cycle
        assert sector(current) == t % 2 and current[-1] == 0
        assert contact_row(current) in expected_masks
        cycle.append(current)
        work['checked_component_coordinates'] += len(root)
        if work['component_sweeps'] == sweep_cap:
            raise RuntimeError('component sweep cap')
        current = sweep(current)
        work['component_sweeps'] += 1
        work['component_gates'] += len(root) - 1
    assert current == root
    assert tuple(t for t, state in enumerate(cycle) if state[0] == 1) == HEAD_PHASES[period]
    assert max(map(max, cycle)) == 6
    return PhaseContactProduct(tuple(cycle), repeats, dict(work))
