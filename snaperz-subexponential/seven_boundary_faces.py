"""Complete first-Q returns when b>=1 and at least two parameters are >=64.

The three-large region uses the bulk table. The remaining faces have one
bounded parameter. Only a=3 and a=7 need residues modulo twelve; all
other faces use modulo four. Source domains need not be invariant.
"""

from collections import Counter
from functools import lru_cache
from itertools import product

from seven_boundary_bulk import BOUND, checked_bound, first_return as bulk_return
from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_outer_transfer import certificate as outer_certificate
from seven_boundary_symbolic import compile_domain
from seven_boundary_three_transfer import verify_certificate as three_certificate
from seven_boundary_thin_transfer import certificate as thin_certificate


INDICES = (1, 3, 4)
# (small parameter index in (b,a,c), lower, upper, modulus)
def families(bound=BOUND):
    checked_bound(bound)
    return ((0, 1, bound-1, 4), (2, 0, bound-1, 4),
            (1, 0, 2, 4), (1, 3, 3, 12), (1, 4, 6, 4),
            (1, 7, 7, 12), (1, 8, bound-1, 4))


FAMILIES = families()


@lru_cache(maxsize=None, typed=True)
def compiled_rules(bound=BOUND):
    sources = families(bound)
    verify_drifts()
    three_certificate()
    outer_certificate()
    if bound == 18:
        thin_certificate()
    groups, work, family_work = {}, Counter(), []
    for family, (small, low, high, modulus) in enumerate(sources):
        initial = [(1, 1), (bound, None), (1, 1), (bound, None), (bound, None), (1, 1)]
        initial[INDICES[small]] = low, high
        residues = [range(modulus)] * 3
        if low == high:
            residues[small] = (low % modulus,)
        costs = Counter()
        for r in product(*residues):
            pieces, construction = compile_domain(tuple(initial), dict(zip(INDICES, r)),
                                                  modulus=modulus, cap=2048 if modulus == 12 else 256,
                                                  use_three=modulus == 12, use_outer=modulus == 12,
                                                  thin_lower=2 if bound == 18 else 8)
            if not pieces:
                continue
            groups[family, r] = pieces
            costs['source_boxes'] += 1
            costs['rules'] += len(pieces)
            for key, value in construction.items():
                costs[key] = max(costs[key], value) if key.startswith('maximum_') else costs[key] + value
            for piece in pieces:
                for name in ('clock', 'visits', 'returns'):
                    degree = max(map(len, getattr(piece, name)), default=0)
                    costs['maximum_'+name+'_degree'] = max(costs['maximum_'+name+'_degree'], degree)
        family_work.append(dict(family=sources[family], **costs))
        for key, value in costs.items():
            work[key] = max(work[key], value) if key.startswith('maximum_') else work[key] + value
    return groups, dict(work), family_work


def first_return(b, a, c, *, bound=BOUND):
    sources = families(bound)
    point = b, a, c
    if (any(type(value) is not int or value < 0 for value in point)
            or b < 1 or sum(value >= bound for value in point) < 2):
        raise ValueError(f'b>=1,a,c>=0 and at least two parameters >={bound} required')
    if min(point) >= bound:
        return bulk_return(*point, bound=bound)
    small = next(i for i, value in enumerate(point) if value < bound)
    family = next(i for i, (index, low, high, _) in enumerate(sources)
                  if index == small and low <= point[small] <= high)
    modulus = sources[family][3]
    pieces = compiled_rules(bound)[0][family, tuple(value % modulus for value in point)]
    original = (1, b, 1, a, c, 1)
    matches = [piece for piece in pieces
               if all(low <= value and (high is None or value <= high)
                      for value, (low, high) in zip(original, piece.box))]
    if len(matches) != 1:
        raise AssertionError('invalid boundary-face partition')
    return matches[0].apply(original)


if __name__ == '__main__':
    import json
    _, work, faces = compiled_rules()
    print(json.dumps(dict(construction=work, families=faces), indent=2))
