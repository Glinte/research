"""Reconstruct and independently verify the finite six-cell invariant.

This constructor uses scalar gates and its own category/pair checks. It
imports the production table only after constructing the complete graph.
The all-occupancy representative lemma is in six-cell-floor.md.
"""

from collections import Counter
from itertools import product

from scalar_counter import _advance


ROOT = (3, 3, 3, 1, 0, 2)


def compatible_prefix(word, work):
    work['prefix_checks'] += 1
    if word[0] <= 0:
        return False
    phase = 1 - word[0] % 2
    for i in range(phase, len(word) - 1, 2):
        work['pair_checks'] += 1
        a, b = word[i:i + 2]
        if not ((a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)):
            return False
    if (len(word) - phase) % 2 and word[-1] > 0 and word[-1] % 2 == 0:
        return False
    return True


def normalized(word, work):
    work['category_coordinates'] += len(word)
    return tuple(a if a <= 4 else 5 if a % 2 else 6 for a in word)


def construct(node_cap=1000, trial_cap=10000):
    """Return a complete finite graph; exhausting either cap raises."""
    work = Counter()
    words, index, rows = [ROOT], {ROOT: 0}, []
    if node_cap < 1:
        raise RuntimeError('certificate node cap')
    for key in words:
        outputs = Counter()
        for source in product(*((a, a + 2) if a >= 5 else (a,) for a in key)):
            work['source_representatives'] += 1
            for boundary in range(9):
                work['boundary_trials'] += 1
                if work['boundary_trials'] > trial_cap:
                    raise RuntimeError('certificate trial cap')
                extended = source + (boundary,)
                if not compatible_prefix(extended, work):
                    continue
                height = 0
                for a in extended:
                    work['height_coordinates'] += 1
                    height += a - 1
                    assert height >= 0
                current = list(extended)
                _advance(current)
                work['scalar_sweeps'] += 1
                work['scalar_gates'] += 6
                target = normalized(current[:6], work)
                assert compatible_prefix(target, work)
                work['vertex_lookups'] += 1
                if target not in index:
                    if len(words) >= node_cap:
                        raise RuntimeError('certificate node cap')
                    index[target] = len(words)
                    words.append(target)
                outputs[index[target]] += 1
        rows.append(dict(sorted(outputs.items())))
    reverse = [[] for _ in words]
    for u, row in enumerate(rows):
        for v in row:
            reverse[v].append(u)
            work['graph_edges'] += 1
    reached, queue = {0}, [0]
    for v in queue:
        for u in reverse[v]:
            work['reverse_edge_visits'] += 1
            if u not in reached:
                reached.add(u)
                queue.append(u)
    assert len(reached) == len(words)
    minima = tuple(min(sum(x[:k]) - k for x in words) for k in range(1, 7))
    assert minima == (0, 2, 3, 3, 5, 5)
    # Comparison is performed only after independent construction has ended.
    from six_cell_floor import PATTERNS
    assert frozenset(words) == PATTERNS
    assert (len(words), work['graph_edges'], work['boundary_trials'],
            work['scalar_sweeps']) == (114, 171, 2745, 1405)
    return dict(status='complete', root=ROOT, categories='0..4 exact; odd >=5; even >=6',
                caps=dict(nodes=node_cap, boundary_trials=trial_cap),
                vertices=words, rows=rows, strongly_connected_vertices=len(reached),
                minimum_prefix_heights=minima, work=dict(work))


if __name__ == '__main__':
    import json
    print(json.dumps(construct(), indent=2))
