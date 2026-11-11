"""Exact constraints on autonomous suffix factors of the full Catalan map.

Omitting just the first two occupancies forces any such factor to be
constant. The erodible restriction is not used in this all-width proof.
"""

from collections import Counter
import json
from pathlib import Path

from snaperz import states, sweep


def suffix_valid(word):
    mass = 0
    for length, value in enumerate(reversed(word), 1):
        if type(value) is not int or value < 0:
            return False
        mass += value
        if mass > length:
            return False
    return True


def suffixes(k):
    if type(k) is not int or k < 0:
        raise ValueError('nonnegative suffix length required')
    yield from (x[1:] for x in states(k+1))


def forcing_pair(word):
    """Two width-k+2 completions give the same output suffix.

    Input suffixes differ by one at their first coordinate. Equality of
    their next latent values, plus injectivity of the finite factor
    update, equates their current latent values.
    """
    word = tuple(word)
    k, mass = len(word), sum(word)
    if not k or not suffix_valid(word) or mass >= k:
        raise ValueError('a valid nonempty suffix with spare mass is required')
    s = k+2-mass
    raised = (word[0]+1,)+word[1:]
    return ((s-1, 1)+word, (1, s-2)+raised)


def recursive_pair(word):
    """The same constraint after independence of one leading cell is known."""
    word = tuple(word)
    k, mass = len(word), sum(word)
    if not k or not suffix_valid(word) or mass >= k:
        raise ValueError('a valid nonempty suffix with spare mass is required')
    raised = (word[0]+1,)+word[1:]
    return (2,)+word, (0,)+raised


def suffix_components(orbits, retained):
    """Exact invariant classes of the projected complete permutation cycles.

    Each projected edge lies on a directed closed walk. Thus undirected
    components here are also strongly connected components. If the graph
    is connected and has a self-loop, every autonomous permutation factor
    is constant. This finite diagnostic does not prove other domains.
    """
    parent, union_attempts, self_loops = {}, 0, 0

    def root(word):
        parent.setdefault(word, word)
        while word != parent[word]:
            parent[word] = parent[parent[word]]
            word = parent[word]
        return word

    for orbit in orbits:
        words = [s[-retained:] if retained else () for s in orbit]
        for a, b in zip(words, words[1:]+words[:1]):
            self_loops += a == b
            parent[root(b)] = root(a)
            union_attempts += 1
    components = len({root(word) for word in parent})
    return {'retained_cells': retained, 'suffix_values': len(parent),
            'components': components, 'projected_self_loops': self_loops,
            'constant_autonomous_factor_certified': components == 1 and self_loops > 0,
            'edge_union_attempts': union_attempts}


def audit(max_width=11):
    work, forcing, graphs = Counter(), [], []
    for k in range(1, max_width-1):
        count = 0
        for z in suffixes(k):
            if sum(z) >= k:
                continue
            x, y = forcing_pair(z)
            ax, ay = sweep(x), sweep(y)
            assert ax[2:] == ay[2:]
            assert x[2:] == z and y[2:] == (z[0]+1,)+z[1:]
            u, v = recursive_pair(z)
            assert sweep(u)[1:] == sweep(v)[1:]
            assert suffix_valid(u) and suffix_valid(v)
            work['forcing_forward_sweeps'] += 4
            work['forcing_forward_gates'] += 2*(k+1)+2*k
            count += 1
        forcing.append({'suffix_width': k, 'same_output_pairs': count,
                        'recursive_same_tail_pairs': count})
    for n in range(2, max_width+1):
        seen, orbits = set(), []
        for x in states(n):
            work['Catalan_states_enumerated'] += 1
            if x in seen:
                continue
            orbit, y = [], x
            while y not in seen:
                seen.add(y)
                orbit.append(y)
                y = sweep(y)
                work['graph_forward_sweeps'] += 1
                work['graph_forward_gates'] += n-1
            assert y == x
            orbits.append(orbit)
        short = suffix_components(orbits, n-2)
        full = suffix_components(orbits, n-1)
        assert short['constant_autonomous_factor_certified']
        assert full['suffix_values'] == len(seen) and full['components'] == len(orbits)
        graphs.append({'width': n, 'states': len(seen), 'physical_cycles': len(orbits),
                       'omit_two': short, 'omit_one_lossless_control': full})
    return {'theorem_domain': 'all Catalan states, not an erodible-only theorem',
            'forcing_pairs': forcing, 'full_domain_graphs': graphs, 'work': dict(work)}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
