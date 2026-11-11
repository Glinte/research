"""Count to the first small Q state or the primitive return in the bulk.

Only Q visits are tested for bulk membership. Ordinary states between Q
returns need not have the boundary shape. Runtime is polynomial in binary
mass, including the finite unbounded-domain certificate construction.
"""

from collections import Counter

from seven_boundary_bulk import BOUND, checked_bound, controllers, first_return
from seven_boundary_symbolic import evaluate


FIELDS = {'clock': 'elapsed', 'visits': 'terminal_visits', 'returns': 'head_one_returns'}


def passage(b, a, c, work=None, *, bound=BOUND):
    checked_bound(bound)
    source = (b, a, c)
    if any(type(value) is not int or value < bound for value in source):
        raise ValueError(f'integer parameters b,a,c>={bound} required')
    work = Counter() if work is None else work
    program = controllers(bound)[tuple(value % 4 for value in source)]
    point = source
    totals = {field: 0 for field in FIELDS.values()}
    totals['boundary_returns'] = 0

    def answer(event):
        return dict(event=event, endpoint=(1, 1, point[0], 1, point[1], point[2], 1), **totals)

    if any(program.shift) and all(value >= low for value, low in zip(point, program.guard)):
        # Every intermediate Q pre-state is in the guard. The final
        # endpoint is allowed to leave it. The residue cycle is primitive,
        # so a nonzero translation cannot skip an earlier root return.
        repeats = 1 + min((value-low)//(-delta)
                          for value, low, delta in zip(point, program.guard, program.shift)
                          if delta < 0)
        for name, field in FIELDS.items():
            # The constructor verifies this polynomial is unchanged by
            # the translation, so no sum over the repetitions is needed.
            totals[field] += repeats * evaluate(program.weights[name], point)
        count = repeats * len(program.phases)
        totals['boundary_returns'] += count
        work['summed_controller_cycles'] += repeats
        work['summed_boundary_returns'] += count
        point = tuple(value + repeats*delta for value, delta in zip(point, program.shift))
        if min(point) < bound:
            return answer('exit')

    # A zero-shift controller closes within its bounded number of phases.
    # After maximal drift summation, or if its initial guard failed, the
    # first failing prefix gives an exit within the same bounded number.
    for _ in program.phases:
        step = first_return(*point, bound=bound)
        point = tuple(step['endpoint'][i] for i in (2, 4, 5))
        for field in FIELDS.values():
            totals[field] += step[field]
        totals['boundary_returns'] += 1
        work['explicit_boundary_returns'] += 1
        if point == source:
            return answer('cycle')
        if min(point) < bound:
            return answer('exit')
    raise AssertionError('proved bulk controller failed to close or exit')


if __name__ == '__main__':
    import json
    print(json.dumps(passage(66, 1000000, 70), indent=2))
