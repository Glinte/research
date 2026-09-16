"""Bounded search for useful local template splits, starting from length alone.

Every evaluated template accepts the same domain. Splits add representable
functions; invariant level sets subsequently remove whole non-root cycles.
Search cost and rejected candidates count toward the construction cost.
"""

import argparse
import copy
import json
import time

from distance_certificate import save
from refinement_experiment import combined_invariant
from snaperz import height
from template_synthesis import Template, catalan_domain, first_state, select_value


class SelectiveTemplate(Template):
    def incoming(self):
        result = {node: [] for node in self.branches}
        for parent, edges in self.branches.items():
            for a, child in edges.items():
                if child:
                    result[child].append((parent, a))
        return result

    def candidates(self):
        incoming = self.incoming()
        useful = {}
        for node in sorted(self.branches, key=lambda v: self.levels[v], reverse=True):
            useful[node] = len(self.branches[node]) > 1 or any(useful.get(c, False)
                                                            for c in self.branches[node].values())
        return sorted((node for node in self.branches if len(incoming[node]) > 1 and useful[node]),
                      key=lambda v: (-self.levels[v], -len(incoming[v]), v))

    def split(self, node):
        """Unmerge one node by incoming edge, preserving its suffix language."""
        arrivals = self.incoming()[node]
        if len(arrivals) < 2:
            raise ValueError("a split requires at least two incoming edges")
        result = copy.copy(self)
        result.branches = {v: dict(edges) for v, edges in self.branches.items()}
        result.levels = dict(self.levels)
        fresh = max(result.branches) + 1
        for parent, a in arrivals[1:]:
            result.branches[fresh] = dict(self.branches[node])
            result.levels[fresh] = self.levels[node]
            result.branches[parent][a] = fresh
            fresh += 1
        result.features = {}
        for v in sorted(result.branches):
            for a in sorted(result.branches[v])[1:]:
                result.features[v, a] = len(result.features)
        result.variables = len(result.features)
        return result

    def signature(self):
        """Canonical rooted graph encoding that preserves intentional copies."""
        names = {self.root: 0, 0: -1}
        queue = [self.root]
        rows = []
        for node in queue:
            row = []
            for a, child in sorted(self.branches[node].items()):
                if child not in names:
                    names[child] = len(queue)
                    queue.append(child)
                row.append((a, names[child]))
            rows.append(tuple(row))
        return tuple(rows)


def emit(record):
    print(json.dumps(record), flush=True)


def selective(n, beam=4, depth=5, max_variables=1500, max_solves=1000, output=None):
    start = time.perf_counter()
    diagram, domain = catalan_domain(n, color=0)
    root = (n,) + (0,) * (n - 1)
    solves = peak_variables = peak_nodes = total_product_edges = 0

    def solve(template, countdown=False):
        nonlocal solves, peak_variables, peak_nodes, total_product_edges
        solves += 1
        peak_variables = max(peak_variables, template.variables)
        peak_nodes = max(peak_nodes, len(template.branches))
        system, stats = template.equations(countdown=countdown)
        total_product_edges += stats['product_edges']
        return system

    def finish(stage, **extra):
        record = dict(stage=stage, n=n, solves=solves, peak_variables=peak_variables,
                      peak_nodes=peak_nodes, total_product_edges=total_product_edges,
                      seconds=time.perf_counter() - start, **extra)
        emit(record)
        return record

    iteration = 0
    while solves < max_solves:
        template = SelectiveTemplate(diagram, domain)
        cardinality = diagram.stats(domain)['cardinality']
        emit(dict(stage='domain', iteration=iteration, cardinality=cardinality,
                  nodes=len(template.branches), variables=template.variables))
        if template.variables > max_variables:
            return finish('variable_limit', cardinality=cardinality)
        system = solve(template)
        selected_template = template if len(system.pivots) < template.variables else None
        selected_system = system
        if selected_template is None:
            countdown = solve(template, countdown=True)
            if not countdown.inconsistent:
                expr, scale = template.instantiate(countdown.solution())
                assert scale == 1
                expr = diagram.shift(expr, -diagram.evaluate(expr, root))
                midpoint = None
                if cardinality % 2 == 0:
                    chosen, _ = select_value(diagram, expr, cardinality // 2)
                    midpoint = first_state(diagram, chosen)
                assert diagram.verify(expr, cardinality, midpoint)
                if output:
                    save(output, diagram, expr, cardinality, midpoint)
                epsilon = int(midpoint is not None and height(midpoint) == 1)
                return finish('solved', period=cardinality, epsilon=epsilon,
                              pulses=(1 + epsilon) * cardinality - n + 1,
                              certificate_nodes=diagram.stats(expr)['nodes'])
            frontier = [(template, [])]
            seen = {template.signature()}
            for generation in range(1, depth + 1):
                options = []
                successes = []
                for parent, path in frontier:
                    for node in parent.candidates():
                        child = parent.split(node)
                        if child.variables > max_variables:
                            continue
                        key = child.signature()
                        if key in seen:
                            continue
                        seen.add(key)
                        if solves >= max_solves:
                            return finish('solve_limit', cardinality=cardinality)
                        system = solve(child)
                        nullity = child.variables - len(system.pivots)
                        new_path = path + [(parent.levels[node], node)]
                        if nullity:
                            weights, _ = combined_invariant(system, n)
                            invariant, _ = child.instantiate(weights)
                            chosen, work = select_value(diagram, invariant, diagram.evaluate(invariant, root))
                            size = diagram.stats(chosen)['cardinality']
                            successes.append((size, child.variables, child, system, new_path))
                        else:
                            # With zero nullity there is no proved semantic score.
                            # Prefer cheap refinements, then greater depth as a
                            # deterministic bounded-search heuristic.
                            options.append((child.variables, -parent.levels[node], len(child.branches),
                                            child, new_path))
                emit(dict(stage='search', iteration=iteration, depth=generation,
                          evaluated=solves, successes=len(successes), frontier_options=len(options)))
                if successes:
                    best = min(successes, key=lambda row: row[:2])
                    _, _, selected_template, selected_system, path = best
                    emit(dict(stage='accepted_splits', path=path,
                              variables=selected_template.variables, cardinality=best[0]))
                    break
                options.sort(key=lambda row: row[:3])
                frontier = [(row[3], row[4]) for row in options[:beam]]
                if not frontier:
                    break
            if selected_template is None:
                return finish('stalled', cardinality=cardinality)
        weights, count = combined_invariant(selected_system, n)
        invariant, _ = selected_template.instantiate(weights)
        chosen, work = select_value(diagram, invariant, diagram.evaluate(invariant, root))
        size = diagram.stats(chosen)['cardinality']
        assert 0 < size < cardinality
        emit(dict(stage='restricted', cardinality=size, basis_count=count,
                  level_set_subproblems=work, variables=selected_template.variables))
        domain = chosen
        diagram.collect(domain)
        iteration += 1
    return finish('solve_limit')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('--beam', type=int, default=4)
    parser.add_argument('--depth', type=int, default=5)
    parser.add_argument('--max-variables', type=int, default=1500)
    parser.add_argument('--max-solves', type=int, default=1000)
    parser.add_argument('--output')
    args = parser.parse_args()
    selective(args.n, args.beam, args.depth, args.max_variables, args.max_solves, args.output)


if __name__ == '__main__':
    main()
