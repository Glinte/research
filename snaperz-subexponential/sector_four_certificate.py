"""Finite local certificate for cap-four cycles in the even sectors.

The 12-step output test is performed on every recurrent graph vertex;
it is not an assumption on the unknown physical period. See the proof
in sector-bounded-four.md. All graph arithmetic is exact.
"""

from collections import deque
from itertools import product


CAP = 4
PERIOD = 12
ALL_VALUES = (1 << (CAP+1))-1


class CertificateFailure(AssertionError):
    pass


def good_pair(a, b):
    return (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)


def local_valid(word, phase, offset, head):
    if head:
        if not word[0] or word[0] % 2 != (1-phase) % 2:
            return False
        mass = 0
        for width, value in enumerate(word, 1):
            mass += value
            if mass < width:
                return False
    return all(good_pair(word[j], word[j+1])
               for j in range((offset+phase) % 2, len(word)-1, 2))


def local_graph(width, incoming, masks, offset, *, head=False):
    """All capped local transitions, with one arbitrary right neighbour.

    masks[t] constrains the first pre-sweep cell, retaining both pulls
    from the preceding gate and the sector's pre-sweep pair condition.
    The outgoing gate is included, even for the last local coordinate.
    """
    period = len(incoming)
    vertices = tuple((t, word) for t in range(period)
                     for word in product(range(CAP+1), repeat=width)
                     if local_valid(word, t, offset, head) and masks[t] >> word[0] & 1)
    lookup = {vertex: i for i, vertex in enumerate(vertices)}
    rows = []
    for t, word in vertices:
        targets = set()
        for following in range(CAP+1):
            if ((offset+width-1+t) % 2 == 0
                    and not good_pair(word[-1], following)):
                continue
            current = list(word)+[following]
            current[0] += incoming[t]
            if current[0] < 0:
                continue
            for j in range(width):
                if current[j] == 1:
                    current[j], current[j+1] = current[j+1]+1, 0
                elif current[j] >= 2:
                    current[j] -= 1
                    current[j+1] += 1
            target = lookup.get(((t+1) % period, tuple(current[:-1])))
            if target is not None:
                targets.add(target)
        rows.append(tuple(sorted(targets)))
    return vertices, tuple(rows)


def cyclic_components(rows):
    """Cyclic strongly connected components, by iterative Kosaraju."""
    seen, finish = set(), []
    for root in range(len(rows)):
        if root in seen:
            continue
        seen.add(root)
        stack = [(root, iter(rows[root]))]
        while stack:
            node, successors = stack[-1]
            following = next(successors, None)
            if following is None:
                finish.append(node)
                stack.pop()
            elif following not in seen:
                seen.add(following)
                stack.append((following, iter(rows[following])))
    reverse = [[] for _ in rows]
    for node, row in enumerate(rows):
        for following in row:
            reverse[following].append(node)
    seen, components = set(), []
    for root in reversed(finish):
        if root in seen:
            continue
        component, stack = [], [root]
        seen.add(root)
        while stack:
            node = stack.pop()
            component.append(node)
            for following in reverse[node]:
                if following not in seen:
                    seen.add(following)
                    stack.append(following)
        if len(component) > 1 or root in rows[root]:
            components.append(tuple(sorted(component)))
    return tuple(sorted(components))


def forced_traces(vertices, rows, output_width):
    """Check every recurrent path's first output_width cells over 12 steps.

    At each offset 1..12 all paths from a fixed vertex have the same
    projected label. At offset 12 that label equals the starting label.
    Thus every actual recurrent path has a 12-periodic projected trace.
    Only phase-zero traces are exported, with no arbitrary path choice.
    """
    traces, checks = set(), 0
    components = cyclic_components(rows)
    for component in components:
        inside = set(component)
        internal = {v: tuple(w for w in rows[v] if w in inside) for v in component}
        for start in component:
            first = vertices[start][1][:output_width]
            trace, reachable = [first], {start}
            for elapsed in range(1, PERIOD+1):
                reachable = {target for node in reachable for target in internal[node]}
                labels = {vertices[node][1][:output_width] for node in reachable}
                checks += 1
                if len(labels) != 1:
                    raise CertificateFailure(('unforced output', start, elapsed, labels))
                label = next(iter(labels))
                if elapsed < PERIOD:
                    trace.append(label)
                elif label != first:
                    raise CertificateFailure(('not 12-periodic', start, first, label))
            if vertices[start][0] == 0:
                traces.add(tuple(trace))
    stats = dict(vertices=len(vertices), edges=sum(map(len, rows)),
                 cyclic_components=len(components), recurrent_vertices=sum(map(len, components)),
                 path_label_checks=checks, phase_zero_traces=len(traces))
    return tuple(sorted(traces)), stats


def outgoing_profile(trace, incoming, offset):
    """Flux and allowable next-cell values from a forced coordinate trace."""
    flux, masks = [], []
    for time, word in enumerate(trace):
        current = list(word)
        current[0] += incoming[time]
        for j in range(len(current)-1):
            if current[j] == 1:
                current[j], current[j+1] = current[j+1]+1, 0
            elif current[j] >= 2:
                current[j] -= 1
                current[j+1] += 1
        effective = current[-1]
        outgoing = effective-trace[(time+1) % PERIOD][-1]
        if (effective < 0 or (effective == 0 and outgoing != 0)
                or (effective == 1 and not -CAP <= outgoing <= 0)
                or (effective >= 2 and outgoing != 1)):
            raise CertificateFailure(('invalid flux', word, effective, outgoing))
        allowed = ALL_VALUES
        if (offset+len(word)-1+time) % 2 == 0:
            allowed = sum(1 << value for value in range(CAP+1)
                          if good_pair(word[-1], value))
        if effective == 1:
            # Pulling zero is a reset demanding a zero neighbour, too.
            allowed &= 1 << (-outgoing)
        if not allowed:
            raise CertificateFailure(('inconsistent neighbour demand', word, outgoing))
        flux.append(outgoing)
        masks.append(allowed)
    return tuple(flux), tuple(masks), (offset+len(trace[0])) % 2


def build_certificate():
    """Exhaust the finite profile closure; any failed check is an error."""
    vertices, rows = local_graph(4, (0, 0), (ALL_VALUES, ALL_VALUES), 0, head=True)
    head_traces, head_stats = forced_traces(vertices, rows, 3)
    initial = tuple(sorted({outgoing_profile(trace, (0,)*PERIOD, 0)
                            for trace in head_traces}))
    profiles, indices = list(initial), {profile: i for i, profile in enumerate(initial)}
    pending, records = deque(initial), []
    while pending:
        profile = pending.popleft()
        incoming, masks, offset = profile
        vertices, rows = local_graph(3, incoming, masks, offset)
        traces, stats = forced_traces(vertices, rows, 1)
        transitions = []
        for trace in traces:
            following = outgoing_profile(trace, incoming, offset)
            if following not in indices:
                indices[following] = len(profiles)
                profiles.append(following)
                pending.append(following)
            transitions.append(dict(trace=[cell[0] for cell in trace], target=indices[following]))
        records.append(dict(profile=indices[profile], **stats, transitions=transitions))
    return dict(period=PERIOD, cap=CAP, head_lookahead=4, spatial_lookahead=3,
                head_stats=head_stats, head_traces=head_traces,
                initial_profiles=tuple(range(len(initial))), profiles=profiles, records=records)
