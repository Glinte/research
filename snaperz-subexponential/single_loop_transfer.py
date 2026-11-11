"""Exact path series when removing one edge makes a weighted graph acyclic.

For a particle graph, widths count the initial particle as well. The
result is finite(z) + pump(z)/(1-return(z)); every component polynomial
has nonnegative integer coefficients. Partial graphs are not accepted.
"""

from collections import Counter, deque
from dataclasses import dataclass

from particle_contact_transfer import ParticleGraph


class TransferLimit(Exception):
    pass


def dense(poly):
    result = [0] * (max(poly, default=0) + 1)
    for degree, coefficient in poly.items():
        result[degree] = coefficient
    while len(result) > 1 and not result[-1]:
        result.pop()
    return tuple(result)


@dataclass
class FeedbackSeries:
    vertices: tuple
    rows: dict
    order: tuple
    accepting: frozenset
    cut: tuple
    finite: tuple
    pump: tuple
    returns: tuple
    work: dict

    def numerator(self):
        result = Counter(dict(enumerate(self.finite)))
        result.update(dict(enumerate(self.pump)))
        for i, a in enumerate(self.finite):
            for j, b in enumerate(self.returns):
                result[i + j] -= a * b
        return dense(result)

    def coefficients(self, max_width):
        if type(max_width) is not int or max_width < 0:
            raise ValueError('nonnegative width required')
        numerator = self.numerator()
        result = []
        for n in range(max_width + 1):
            value = numerator[n] if n < len(numerator) else 0
            value += sum(self.returns[j] * result[n - j]
                         for j in range(1, min(n + 1, len(self.returns))))
            result.append(value)
        return result

    def unit_loop_length(self):
        terms = [(i, c) for i, c in enumerate(self.returns) if c]
        if len(terms) != 1 or terms[0][1] != 1:
            raise ValueError('return polynomial is not a single unit monomial')
        return terms[0][0]

    def coefficient(self, width):
        if type(width) is not int or width < 0:
            raise ValueError('nonnegative width required')
        period = self.unit_loop_length()
        return ((self.finite[width] if width < len(self.finite) else 0)
                + sum(value for degree, value in enumerate(self.pump)
                      if width >= degree and (width - degree) % period == 0))

    def paths(self, source, targets, max_walk_nodes=100000):
        """List DAG paths only; a cap raises and supplies no classification."""
        if type(max_walk_nodes) is not int or max_walk_nodes < 1:
            raise ValueError('positive path-work budget required')
        result, pending, visited = [], [(source,)], 0
        while pending:
            path = pending.pop()
            if visited == max_walk_nodes:
                raise TransferLimit('DAG path enumeration budget')
            visited += 1
            if path[-1] in targets:
                result.append(path)
            pending.extend(path + (target,) for target, _ in reversed(self.rows[path[-1]]))
        return tuple(result)


def feedback_series(graph, max_work=10000000):
    if not isinstance(graph, ParticleGraph):
        raise ValueError('a completed particle graph is required')
    if type(max_work) is not int or max_work < 1:
        raise ValueError('positive work budget required')
    work = Counter()

    def charge(name, amount=1):
        if work['selected_work'] + amount > max_work:
            raise TransferLimit('feedback-series construction budget')
        work[name] += amount
        work['selected_work'] += amount

    reverse = [[] for _ in graph.rows]
    for source, row in enumerate(graph.rows):
        for target, weight in row:
            charge('graph_edge_scans')
            if type(weight) is not int or weight < 1:
                raise ValueError('positive integer weights required')
            reverse[target].append(source)
    good, queue = set(graph.accepting), deque(sorted(graph.accepting))
    while queue:
        for source in reverse[queue.popleft()]:
            charge('reverse_edge_scans')
            if source not in good:
                good.add(source)
                queue.append(source)
    if 0 not in good:
        raise ValueError('initial vertex cannot reach acceptance')
    rows = {i: tuple((j, m) for j, m in graph.rows[i] if j in good) for i in sorted(good)}

    # Every single-edge feedback set must intersect this cycle. Try its
    # edges in a deterministic order; the first edge need not break the
    # other cycles. Every failed topological scan is charged too.
    color, stack, path, positions, cycle = {}, [], [], {}, None
    for start in rows:
        if start in color:
            continue
        color[start] = 1
        stack.append((start, iter(rows[start])))
        positions[start] = len(path)
        path.append(start)
        while stack and cycle is None:
            source, edges = stack[-1]
            edge = next(edges, None)
            if edge is None:
                stack.pop(); path.pop(); positions.pop(source); color[source] = 2
                continue
            target, _ = edge
            charge('cycle_search_edges')
            if color.get(target) == 1:
                cycle = path[positions[target]:]
            elif target not in color:
                color[target] = 1
                positions[target] = len(path)
                path.append(target)
                stack.append((target, iter(rows[target])))
        if cycle is not None:
            break
    if cycle is None:
        raise ValueError('successful graph is acyclic')
    cycle_edges = sorted(zip(cycle, cycle[1:] + cycle[:1]))
    for source, target in cycle_edges:
        charge('feedback_candidates')
        dag, indegree = {}, {i: 0 for i in rows}
        for i, row in rows.items():
            charge('candidate_vertex_scans')
            dag[i] = []
            for j, m in row:
                charge('candidate_edge_scans')
                if (i, j) != (source, target):
                    dag[i].append((j, m))
                    indegree[j] += 1
            dag[i] = tuple(dag[i])
        queue = deque(i for i in rows if not indegree[i])
        order = []
        while queue:
            i = queue.popleft()
            order.append(i)
            charge('dag_vertex_scans')
            for j, _ in dag[i]:
                charge('dag_edge_scans')
                indegree[j] -= 1
                if not indegree[j]:
                    queue.append(j)
        if len(order) == len(rows):
            break
    else:
        raise ValueError('more than one feedback edge is required')
    weight = dict(rows[source])[target]

    def path_polynomials(start):
        polys = {i: Counter() for i in rows}
        polys[start][0] = 1
        for i in order:
            for j, multiplicity in dag[i]:
                for length, number in polys[i].items():
                    charge('polynomial_edge_terms')
                    polys[j][length + 1] += multiplicity * number
        return polys

    initial, after_cut = path_polynomials(0), path_polynomials(target)
    finite, tail, pump = Counter({0: 1}), Counter(), Counter()
    for accepting in graph.accepting:
        for length, number in initial[accepting].items():
            finite[length + 1] += number
        tail.update(after_cut[accepting])
    for a, left in initial[source].items():
        for b, right in tail.items():
            charge('pump_product_terms')
            pump[a + b + 2] += weight * left * right
    returns = {length + 1: weight * number for length, number in after_cut[source].items()}
    return FeedbackSeries(tuple(rows), dag, tuple(order), graph.accepting,
                          (source, target, weight), dense(finite), dense(pump),
                          dense(returns), dict(work))
