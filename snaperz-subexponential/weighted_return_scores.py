"""Exact score certificates on supplied finite weighted return tables.

Every section row is read. This verifier and finite linear-family solver
do not construct a succinct return table or assume a free orbit oracle.
Durations are binary integers; no physical excursion is expanded.
"""

from dataclasses import dataclass
from fractions import Fraction

from algebraic_membership import Poly, SynthesisLimit
from approximate_potential import nearest_integer
from invariant_score_counter import _EliminationWork, _affine_restriction, _quadratic_space
from robust_root_isolation import loss_certificate


def _rationals(values, size):
    values = tuple(values)
    if len(values) != size or any(type(v) not in (int, Fraction) for v in values):
        raise ValueError('one exact rational per section state required')
    return tuple(map(Fraction, values))


@dataclass(frozen=True)
class ReturnTable:
    image: tuple
    durations: tuple
    observable: tuple
    root: int = 0

    def __post_init__(self):
        for field in ('image', 'durations', 'observable'):
            object.__setattr__(self, field, tuple(getattr(self, field)))
        size = len(self.image)
        if (not size or type(self.root) is not int or not 0 <= self.root < size or
                any(type(j) is not int for j in self.image) or
                set(self.image) != set(range(size))):
            raise ValueError('a nonempty permutation and valid root required')
        if (len(self.durations) != size or
                any(type(t) is not int or t < 1 for t in self.durations)):
            raise ValueError('positive integer durations required')
        if (len(self.observable) != size or
                any(type(q) is not int or not 0 <= q <= t
                    for q, t in zip(self.observable, self.durations))):
            raise ValueError('integer excursion observables between zero and duration required')

    @property
    def size(self):
        return len(self.image)


def divisors(table, normalization='exact'):
    if normalization == 'exact':
        return table.durations
    if normalization == 'dyadic':
        return tuple(1 << (t.bit_length()-1) for t in table.durations)
    if normalization == 'unit':
        return (1,)*table.size
    raise ValueError('normalization must be exact, dyadic, or unit')


def verify(table, scores, potentials, normalization='exact'):
    """Verify both certificates with no cycle discovery or physical expansion.

The caller supplies the complete section table, including exact excursion
observables. Soundness of a table's connection to another system needs a
separate proof. A failed sufficient certificate is inconclusive.
"""
    s = _rationals(scores, table.size)
    h = _rationals(potentials, table.size)
    b = divisors(table, normalization)
    invariance = sum((s[j]-s[i])**2 for i, j in enumerate(table.image))
    booleanity = sum(t*a*a*(a-1)**2 for t, a in zip(table.durations, s))
    clock = sum((h[j]-h[i]-t*s[i])**2/d for i, (j, t, d) in
                enumerate(zip(table.image, table.durations, b)) if i != table.root)
    square = tuple(a*a for a in s)
    cubic = tuple(3*a*a-2*a*a*a for a in s)

    def readout(values):
        return {'elapsed': sum(t*a for t, a in zip(table.durations, values)),
                'observable': sum(q*a for q, a in zip(table.observable, values))}

    squared, smoothed = readout(square), readout(cubic)
    exact_flags = {'invariance': invariance == 0, 'root_normalization': s[table.root] == 1,
                   'clock_budget': clock < 1}
    exact_pass = all(exact_flags.values())
    exact = {'checks': exact_flags, 'certified': exact_pass,
             'counts': {k: int(v//1) for k, v in squared.items()} if exact_pass else None,
             'readout_excess_bound': clock if all(exact_flags[k] for k in
                 ('invariance', 'root_normalization')) else None}
    rho = min(table.durations)  # Safe even for a foreign return fixed point.
    robust = loss_certificate(booleanity, invariance, s[table.root], clock,
                              minimum_foreign_cycle_length=rho)
    robust['counts'] = ({k: nearest_integer(v) for k, v in smoothed.items()}
                        if robust['canonical_certified'] else None)
    return {'normalization': normalization, 'booleanity': booleanity,
            'invariance': invariance, 'root_value': s[table.root], 'clock_loss': clock,
            'squared_readout': squared, 'cubic_readout': smoothed,
            'exact': exact, 'robust': robust,
            'foreign_physical_duration_lower_bound': rho,
            'work': {'section_rows': table.size, 'physical_phases_expanded': 0,
                     'maximum_duration_bits': max(table.durations).bit_length(),
                     'input_table_construction_included': False}}


def clock_phase_value(table, scores, potentials, state, phase):
    """Random-access minimizing physical clock, with section endpoints fixed."""
    if (type(state) is not int or not 0 <= state < table.size or
            type(phase) is not int or not 0 <= phase < table.durations[state]):
        raise ValueError('valid section state and phase required')
    if len(scores) != table.size or len(potentials) != table.size:
        raise ValueError('one value per section state required')
    j, t = table.image[state], table.durations[state]
    a, c, score = _rationals((potentials[state], potentials[j], scores[state]), 3)
    if phase == 0:
        return a
    if state == table.root:
        return c-(t-phase)*score
    return a+Fraction(phase, t)*(c-a)


def solve_linear(table, score_features, clock_features, score_offset=None, clock_offset=None,
                 normalization='exact', require_invariance=True, max_parameters=80,
                 max_elimination_updates=2000000):
    """Minimize weighted clock loss in explicitly supplied rational affine spans.

By default also enforce exact score invariance and root normalization.
With require_invariance=False, the score must be fixed; the resulting
clock is checked against the robust certificate. No nonlinear score
optimization or compressed aggregation is claimed.
"""
    if type(require_invariance) is not bool:
        raise ValueError('Boolean invariance mode required')
    if type(max_parameters) is not int or max_parameters < 1:
        raise ValueError('positive parameter cap required')
    work = _EliminationWork(max_elimination_updates)
    matrices = []
    for matrix in (score_features, clock_features):
        rows = tuple(tuple(row) for row in matrix)
        if len(rows) != table.size:
            raise ValueError('one feature row per section state required')
        matrices.append(tuple(_rationals(row, len(rows[0])) for row in rows))
    sf, hf = matrices
    ns, nh = len(sf[0]), len(hf[0])
    total = ns+nh
    if total > max_parameters:
        raise SynthesisLimit('weighted return parameter cap; no family conclusion')
    if not require_invariance and ns:
        raise ValueError('robust clock synthesis requires a fixed score')
    so = _rationals([0]*table.size if score_offset is None else score_offset, table.size)
    ho = _rationals([0]*table.size if clock_offset is None else clock_offset, table.size)
    b = divisors(table, normalization)

    def finish(values, minimum, feasible_dimension):
        s = [v+sum(a*c for a, c in zip(row, values[:ns])) for row, v in zip(sf, so)]
        h = [v+sum(a*c for a, c in zip(row, values[ns:])) for row, v in zip(hf, ho)]
        checked = verify(table, s, h, normalization)
        assert checked['clock_loss'] == minimum
        passed = (checked['exact']['certified'] if require_invariance
                  else checked['robust']['canonical_certified'])
        return {'status': 'certified' if passed else 'certificate_infeasible_in_family',
                'minimum_clock_loss': minimum, 'feasible_affine_dimension': feasible_dimension,
                'score_parameters': values[:ns], 'clock_parameters': values[ns:],
                'scores': s, 'potentials': h, 'verification': checked,
                'work': {**work.record(), 'section_rows_compiled': table.size,
                         'feature_entries_read': table.size*total,
                         'physical_phases_expanded': 0}}

    if not total:
        checked = verify(table, so, ho, normalization)
        return finish([], checked['clock_loss'], 0)
    variables = [Poly.variable(total, i) for i in range(total)]
    s = [v+sum(a*c for a, c in zip(row, variables[:ns])) for row, v in zip(sf, so)]
    h = [v+sum(a*c for a, c in zip(row, variables[ns:])) for row, v in zip(hf, ho)]
    zero = Poly(total, {})
    feasibility = (zero+(s[table.root]-1)**2+
                   sum((s[j]-s[i])**2 for i, j in enumerate(table.image))
                   if require_invariance else zero)
    loss = zero+sum((h[j]-h[i]-t*s[i])**2*Fraction(1, d) for i, (j, t, d) in
                   enumerate(zip(table.image, table.durations, b)) if i != table.root)
    space = _quadratic_space(feasibility, work)
    if space['minimum']:
        return {'status': 'certificate_infeasible_in_family',
                'reason': 'no_exact_invariant_normalized_score',
                'minimum_feasibility_loss': space['minimum'],
                'work': {**work.record(), 'section_rows_compiled': table.size,
                         'feature_entries_read': table.size*total,
                         'physical_phases_expanded': 0}}
    reduced = _affine_restriction(loss, space['origin'], space['directions'])
    if isinstance(reduced, Poly):
        optimum = _quadratic_space(reduced, work)
        free, minimum = optimum['origin'], optimum['minimum']
    else:
        free, minimum = [], reduced
    values = [v+sum(direction[i]*a for direction, a in zip(space['directions'], free))
              for i, v in enumerate(space['origin'])]
    return finish(values, minimum, len(space['directions']))
