"""Unbounded symbolic checks for the nested seven-cell channel identities."""

from collections import Counter
from five_cell_certificate import equal, match, plus, restrict
from six_return_certificate import sweep_parts, transition


INITIAL = tuple((i, 0) for i in range(6))


def section_parts(box, state):
    pending, inside, outside = [(box, 0, 0)], [], []
    while pending:
        domain, index, small = pending.pop()
        if small >= 4:
            inside.append(domain)
        elif small + 6 - index < 4:
            outside.append(domain)
        else:
            for low, high, increment in ((0, 6, 1), (7, None, 0)):
                part = restrict(domain, state[index], low, high)
                if part is not None:
                    pending.append((part, index + 1, small + increment))
    return inside, outside


def observations(box, tail):
    """Split only bounded observation prefixes; late injections are arithmetic."""
    for head in range(8):
        domain = restrict(box, tail[0], head, head if head < 7 else None)
        if domain is None:
            continue
        pending = [(domain, ((-1, 1),) + tail, int(head == 7))]
        explicit = min(head + 1, 6)
        for step in range(explicit):
            following = []
            for part, state, count in pending:
                yes, no = match(part, ((state[-1], 1, 1),))
                counted = [(p, count) for p in no]
                if yes is not None:
                    counted.append((yes, count + 1))
                for p, visits in counted:
                    if step + 1 == explicit:
                        following.append((p, state, visits))
                    else:
                        following.extend((q, y, visits) for q, y in sweep_parts(p, state))
            pending = following
        for part, _, visits in pending:
            yield part, visits


def clock_add(clock, head):
    answer = list(clock)
    index, offset = head
    answer[-1] += offset + 1
    if index >= 0:
        answer[index] += 1
    return tuple(answer)


def normalize_clock(clock, box):
    answer = list(clock)
    for i, (low, high) in enumerate(box):
        if low == high:
            answer[-1] += answer[i] * low
            answer[i] = 0
    return tuple(answer)


def nonempty(box, minimum_sum):
    if minimum_sum is None:
        return True
    # The normal branch additionally requires B+D>=22. For a rectangular
    # box, its maximal B+D decides whether that intersection is nonempty.
    upper_b, upper_d = box[1][1], box[3][1]
    return upper_b is None or upper_d is None or upper_b + upper_d >= minimum_sum


def certify(kind):
    if kind == 'normal':
        box = ((1, 1), (6, None), (3, 3), (4, None), (14, None), (7, None))
        steps, minimum_sum = 8, 22
        target = ((-1, 1), (1, -4), (-1, 3), (3, 4), (4, 0), (5, 0))
        clock, visits = (1, 1, 1, 1, 1, 1, 13), 5  # M+12
    elif kind == 'wrap':
        box = ((1, 1), (2, 2), (3, 3), (20, None), (19, None), (7, None))
        steps, minimum_sum = 10, None
        target = ((-1, 1), (3, -2), (-1, 3), (-1, 4), (4, -5), (5, 5))
        clock, visits = (1, 1, 1, 1, 1, 1, 18), 5  # M+17
    elif kind == 'exit':
        box = ((1, 1), (2, 2), (3, 3), (20, None), (14, 18), (7, None))
        steps, minimum_sum = 8, None
        target = ((-1, 1), (5, 10), (3, 0), (-1, 3), (-1, 4), (4, -12))
        clock, visits = (0, 0, 0, 1, 1, 0, 11), 4
    elif kind == 'entry':
        box = ((2, 2), (0, 0), (2, 2), (20, None), (19, None), (4, 4))
        steps, minimum_sum = 9, None
        target = ((-1, 1), (3, -2), (-1, 3), (-1, 4), (4, -5), (-1, 7))
        clock, visits = (1, 1, 1, 1, 1, 1, 16), 5  # M+15
    else:
        raise ValueError('unknown channel branch')
    pending = [(box, INITIAL, (0,) * 7, 0)]
    work = Counter()
    for step in range(steps):
        following = []
        for domain, state, elapsed, count in pending:
            work['symbolic_pre_states'] += 1
            inside, _ = section_parts(domain, state)
            if kind == 'entry' and step == 0:
                if section_parts(domain, state)[1]:
                    raise AssertionError('entry source is not in the section')
            elif any(nonempty(part, minimum_sum) for part in inside):
                raise AssertionError('premature target-section visit')
            for observed, added in observations(domain, state):
                for part, endpoint in transition(observed, state):
                    if nonempty(part, minimum_sum):
                        following.append((part, endpoint, clock_add(elapsed, state[0]), count + added))
        if not following:
            raise AssertionError('symbolic family was lost')
        pending = following
    for domain, state, elapsed, count in pending:
        if not all(equal(x, y, domain) for x, y in zip(state, target)):
            raise AssertionError('channel endpoint identity failed')
        if normalize_clock(elapsed, domain) != normalize_clock(clock, domain) or count != visits:
            raise AssertionError('channel clock or terminal count failed')
        inside, outside = section_parts(domain, state)
        forbidden = outside if kind == 'exit' else inside
        if any(nonempty(part, minimum_sum) for part in forbidden):
            raise AssertionError('wrong endpoint section membership')
    # Every split above is an exhaustive, disjoint interval split. Discarded
    # boxes have empty intersection with the stated B+D guard. The checks
    # therefore cover the entire unbounded input family, not sampled points.
    return dict(kind=kind, head_one_returns=steps, terminal_visits=visits,
                final_boxes=len(pending), work=dict(work))


def verify_certificate():
    return [certify(kind) for kind in ('normal', 'wrap', 'exit', 'entry')]


if __name__ == '__main__':
    import json
    print(json.dumps(verify_certificate(), indent=2))
