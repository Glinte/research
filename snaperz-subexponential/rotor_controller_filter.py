"""Search one auxiliary-bit template with an explicit mod-10 rotor potential.

This algebraic filter is sufficient for a phase potential. It is not
necessary for every possible graph: a character may need a larger modulus.
The unrestricted native search in rotor_controller_search.cpp is separate.
"""

from itertools import product

from rotor_clock_obstruction import AUXILIARY_BITS, canonical_boundaries
from rotor_pair import invoke
from rotor_register import shared_register_graph, shared_register_mask


def candidate_wirings():
    """Enumerate compatible wirings for all 10^5 potential assignments."""
    candidates = {}
    assignments = multiplicity = 0
    for slope, k0, k1, k2, mu in product(range(10), repeat=5):
        intercepts = (k0, k1, k2)
        slopes = (slope, (slope + 2) % 10, (slope + 2) % 10)
        values = [(k + mult * d) % 10 for k, d in zip(intercepts, slopes)
                  for mult in (1, 3)] + [1, mu, 0]
        required = [(k + mult * d) % 10 for k, d in zip(intercepts, slopes)
                    for mult in (0, 4)] + [2, 0, (mu - 4) % 10, (mu + 4) % 10]
        choices = [tuple(i for i, value in enumerate(values) if value == target)
                   for target in required]
        if all(choices):
            assignments += 1
            for routing in product(*choices):
                multiplicity += 1
                candidates.setdefault(routing, (slope, k0, k1, k2, mu))
    return candidates, assignments, multiplicity


def boundary_memories():
    return tuple(shared_register_mask(state, clock, 3) | (aux << 10)
                 for (state, clock), aux in zip(canonical_boundaries(), AUXILIARY_BITS))


def search():
    candidates, assignments, multiplicity = candidate_wirings()
    memories = boundary_memories()
    survivors = [0] * 11
    solutions = []
    for routing, potential in candidates.items():
        graph = shared_register_graph(3, routing, auxiliary_switches=1)
        survivors[0] += 1
        for t, memory in enumerate(memories):
            sink, after = invoke(graph, memory)
            if sink != -1 or after != memories[(t + 1) % 10]:
                break
            survivors[t + 1] += 1
        else:
            solutions.append(dict(routing=routing, potential_parameters=potential))
    return dict(bound=3, auxiliary_switches=1, potential_modulus=10,
                potential_assignments_examined=10**5,
                compatible_potential_assignments=assignments,
                candidate_multiplicity=multiplicity, distinct_wirings=len(candidates),
                survivors_after_each_check=survivors, solutions=solutions,
                scope='Only graphs admitting the specified mod-10 potential')


if __name__ == '__main__':
    import json

    print(json.dumps(search(), indent=2))
