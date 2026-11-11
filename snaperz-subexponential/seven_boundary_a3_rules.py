"""Complete positive first Q returns for (1,1,b,1,3,c,1), b>=18,c>=19."""

from collections import Counter
from functools import lru_cache

from seven_boundary_drift_certificate import verify_drifts
from seven_boundary_outer_transfer import certificate
from seven_boundary_symbolic import compile_domain
from seven_boundary_three_transfer import verify_certificate


@lru_cache(maxsize=1)
def compiled_rules():
    verify_drifts()
    verify_certificate()
    certificate()
    groups, work = {}, Counter()
    for rb in range(12):
        for rc in range(12):
            pieces, costs = compile_domain(((1, 1), (18, None), (1, 1), (3, 3), (19, None), (1, 1)),
                                           {1: rb, 4: rc}, cap=2048, use_outer=True)
            groups[rb, rc] = pieces
            work['rules'] += len(pieces)
            for key, value in costs.items():
                work[key] = max(work[key], value) if key.startswith('maximum_') else work[key] + value
            for piece in pieces:
                for name in ('clock', 'visits', 'returns'):
                    degree = max(map(len, getattr(piece, name)), default=0)
                    work['maximum_' + name + '_degree'] = max(work['maximum_' + name + '_degree'], degree)
    return groups, dict(work)


def first_return(b, c):
    if type(b) is not int or type(c) is not int or b < 18 or c < 19:
        raise ValueError('integers b>=18 and c>=19 required')
    groups, _ = compiled_rules()
    original = (1, b, 1, 3, c, 1)
    matches = [piece for piece in groups[b % 12, c % 12]
               if all(low <= value and (high is None or value <= high)
                      for value, (low, high) in zip(original, piece.box))]
    if len(matches) != 1:
        raise AssertionError('invalid compiled residue partition')
    return matches[0].apply(original)


if __name__ == '__main__':
    import json
    _, work = compiled_rules()
    print(json.dumps(work, indent=2))
