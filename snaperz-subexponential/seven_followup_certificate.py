"""Unbounded symbolic proof of the four pieces of the seven-cell follow-up."""

from five_cell_certificate import equal
from six_return_certificate import transition
from seven_channel_certificate import (INITIAL, clock_add, nonempty, normalize_clock,
                                       observations, section_parts)


def certify(kind):
    if kind == 'normal':
        box = ((1, 1), (10, None), (3, 3), (4, None), (9, 13), (7, None))
        steps, minimum_sum = 8, 22
        target = ((-1, 1), (1, -4), (-1, 3), (3, 4), (4, 0), (5, 0))
        clock, visits = (1, 1, 1, 1, 1, 1, 13), 5
        initial_section, final_section = False, False
    elif kind == 'exit':
        box = ((1, 1), (6, 6), (3, 3), (16, None), (9, 13), (7, None))
        steps, minimum_sum = 6, None
        target = ((-1, 1), (5, 5), (-1, 4), (-1, 3), (3, 4), (4, -7))
        clock, visits = (0, 0, 0, 1, 1, 0, 15), 4
        initial_section, final_section = False, True
    elif kind == 'lead':
        box = ((12, None), (0, 0), (19, None), (3, 3), (4, 4), (4, 8))
        steps, minimum_sum = 1, None
        target = ((-1, 1), (2, -1), (-1, 3), (-1, 4), (5, 5), (0, -5))
        clock, visits = (1, 0, 0, 0, 0, 0, 1), 1
        initial_section, final_section = None, False
    elif kind == 'endpoint':
        box = ((1, 1), (12, None), (20, None), (3, 3), (4, 4), (2, 6))
        steps, minimum_sum = 1, None
        target = ((1, 0), (-1, 0), (2, -1), (-1, 3), (-1, 4), (5, 2))
        clock, visits = (0, 0, 0, 0, 0, 0, 2), 0
        initial_section, final_section = True, None
    else:
        raise ValueError('unknown follow-up branch')

    pending, checked = [(box, INITIAL, (0,) * 7, 0)], 0
    for step in range(steps):
        following = []
        for domain, state, elapsed, count in pending:
            checked += 1
            required = initial_section if step == 0 else False
            if required is not None:
                inside, outside = section_parts(domain, state)
                forbidden = outside if required else inside
                if any(nonempty(part, minimum_sum) for part in forbidden):
                    raise AssertionError('unexpected intermediate section membership')
            for observed, added in observations(domain, state):
                for part, endpoint in transition(observed, state):
                    if nonempty(part, minimum_sum):
                        following.append((part, endpoint, clock_add(elapsed, state[0]), count + added))
        if not following:
            raise AssertionError('symbolic domain was lost')
        pending = following
    for domain, state, elapsed, count in pending:
        if not all(equal(x, y, domain) for x, y in zip(state, target)):
            raise AssertionError('false follow-up endpoint')
        if normalize_clock(elapsed, domain) != normalize_clock(clock, domain) or count != visits:
            raise AssertionError('false follow-up clock or observation')
        if final_section is not None:
            inside, outside = section_parts(domain, state)
            forbidden = outside if final_section else inside
            if any(nonempty(part, minimum_sum) for part in forbidden):
                raise AssertionError('false follow-up endpoint membership')
    return dict(kind=kind, final_boxes=len(pending), symbolic_pre_states=checked,
                head_one_returns=steps, terminal_visits=visits)


def verify_certificate():
    return [certify(kind) for kind in ('normal', 'exit', 'lead', 'endpoint')]


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))
