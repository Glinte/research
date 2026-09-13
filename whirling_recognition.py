"""Bounded recognition tests for four precise Catalan whirling actions.

These construct finite state tables. They are fingerprints, not a fast
Snaperz algorithm or a search over all possible coordinate encodings.
"""

from collections import Counter, defaultdict
from itertools import permutations, product
import json

from snaperz import catalan_number, states, sweep


def cumulative(x):
    out = [0]
    for a in x:
        out.append(out[-1] + a)
    return tuple(out)


def area(x):
    """Heights immediately before each up-step of the Dyck word."""
    out, height = [], 0
    for a in x:
        for _ in range(a):
            out.append(height)
            height += 1
        height -= 1
    return tuple(out)


def endpoints(x):
    """Inclusive preorder subtree endpoints, including root and final leaf."""
    degrees = x + (0,)
    result = []
    for start in range(len(degrees)):
        pending = 1
        for end in range(start, len(degrees)):
            pending += degrees[end] - 1
            if pending == 0:
                result.append(end)
                break
        else:
            raise ValueError('invalid preorder degree sequence')
    return tuple(result)


def noncrossing_rg(n):
    """Restricted-growth words with no alternating two-block pattern abab."""
    def extend(word):
        if len(word) == n:
            yield word
            return
        for a in range(1, max(word, default=0) + 2):
            # A new crossing must end at the appended position.
            if any(word[i] == word[k] != word[j] == a
                   for i in range(len(word))
                   for j in range(i + 1, len(word))
                   for k in range(j + 1, len(word))):
                continue
            yield from extend(word + (a,))
    yield from extend(())


def families(n):
    xs = tuple(states(n))
    return {
        'cumulative': tuple(map(cumulative, xs)),
        'area': tuple(map(area, xs)),
        'subtree_endpoints': tuple(map(endpoints, xs)),
        'noncrossing_rg': tuple(noncrossing_rg(n)),
    }


def whirl_tables(words):
    """Cycle through ALL legal values in each fixed coordinate fibre."""
    tables = []
    for i in range(len(words[0])):
        fibres = defaultdict(list)
        for word in words:
            fibres[word[:i] + word[i + 1:]].append(word)
        forward, backward = {}, {}
        for fibre in fibres.values():
            fibre.sort(key=lambda word: word[i])
            for j, word in enumerate(fibre):
                forward[word] = fibre[(j + 1) % len(fibre)]
                backward[word] = fibre[(j - 1) % len(fibre)]
        tables.append((forward, backward))
    return tables


def whirl_sweep(word, tables, order, directions):
    for i, direction in zip(order, directions):
        word = tables[i][direction][word]
    return word


def cycle_profile(words, action):
    todo = set(words)
    counts = Counter()
    while todo:
        start = word = min(todo)
        length = 0
        while word in todo:
            todo.remove(word)
            length += 1
            word = action(word)
        assert word == start, 'action is not a permutation of the supplied set'
        counts[length] += 1
    return sorted(counts.items())


def local_gate(x, i):
    a, b = x[i:i + 2]
    pair = (0, b) if a == 0 else (b + 1, 0) if a == 1 else (a - 1, b + 1)
    return x[:i] + pair + x[i + 2:]


def ordinary_gate(x, i):
    """Inverse whirling at cumulative coordinate i+1."""
    a, b = x[i:i + 2]
    floor = max(0, i + 1 - sum(x[:i]))
    left = a - 1 if a > floor else a + b
    return x[:i] + (left, a + b - left) + x[i + 2:]


def bottom_swap(x, i):
    """Swap legal occupancies 0 and 1, preserving the pair's total."""
    a, b = x[i:i + 2]
    if sum(x[:i]) >= i + 1 and a + b > 0 and a <= 1:
        return x[:i] + (1 - a, a + b - (1 - a)) + x[i + 2:]
    return x


def ordinary_sweep(x):
    for i in range(len(x) - 1):
        x = ordinary_gate(x, i)
    return x


def recognition_audit(n=3):
    target = cycle_profile(states(n), sweep)
    report = {}
    for name, words in families(n).items():
        assert len(words) == len(set(words)) == catalan_number(n)
        tables = whirl_tables(words)
        active = [i for i, (forward, _) in enumerate(tables)
                  if any(word != image for word, image in forward.items())]
        profiles = Counter()
        matches, trials = [], 0
        for order in permutations(active):
            for directions in product((0, 1), repeat=len(active)):
                profile = cycle_profile(words, lambda word: whirl_sweep(
                    word, tables, order, directions))
                profiles[tuple(profile)] += 1
                trials += 1
                if profile == target:
                    matches.append(dict(order=order, directions=directions))
        report[name] = dict(states=len(words), active_coordinates=active,
                            schedules=trials, matches=matches,
                            profiles=[dict(cycles=profile, schedules=count)
                                      for profile, count in sorted(profiles.items())])
    return dict(n=n, snaperz_cycles=target, candidates=report)


def audit(max_n=8):
    gate_checks, profile_rows = 0, []
    for n in range(1, max_n + 1):
        xs = tuple(states(n))
        for x in xs:
            for i in range(n - 1):
                assert local_gate(x, i) == ordinary_gate(bottom_swap(x, i), i)
                gate_checks += 1
        # Family construction is audited separately from action recognition.
        for words in families(n).values():
            assert len(words) == len(set(words)) == catalan_number(n)
        profile_rows.append(dict(n=n, ordinary_cycles=cycle_profile(xs, ordinary_sweep),
                                 snaperz_cycles=cycle_profile(xs, sweep)))
    return dict(guarded_factorization_gate_checks=gate_checks,
                profiles=profile_rows, recognition=recognition_audit(),
                scope='Finite recognition test; factorization was already in Round 14')


if __name__ == '__main__':
    print(json.dumps(audit(), indent=2))
