"""Select small groups of history distinctions and discard them after a cut.

This is an exact bounded constructor, not a subexponential algorithm. It
searches contiguous remembered-coordinate windows, ordered by memory width
and template cost, and accounts for all candidate synthesis work.
"""

import argparse
import json
import resource
import time

from distance_certificate import save
from modular_rank import PrimeSystem
from refinement_experiment import combined_invariant
from selective_refinement import SelectiveTemplate
from snaperz import height
from template_synthesis import catalan_domain, first_state, select_value


class TemplateBudgetExceeded(ValueError):
    pass


class WindowTemplate(SelectiveTemplate):
    def __init__(self, diagram, domain, start, width, stop, max_variables=2000):
        n = diagram.n
        if not (0 <= start < start + width < stop <= n - 1):
            raise ValueError('requires 0 <= start < start+width < stop <= n-1')
        self.diagram, self.domain = diagram, domain
        self.cardinality = diagram.stats(domain)['cardinality']
        self.branches, self.levels, self.features = {}, {}, {}
        memo = {}
        variables = 0

        def visit(node, history):
            nonlocal variables
            if node == 0:
                return 0
            level, edges = diagram.nodes[node]
            if level >= stop:
                history = ()
            key = node, history
            if key in memo:
                return memo[key]
            branches = {a: visit(child, history + (a,) if start <= level < start + width else history)
                        for a, _, child in edges}
            variables += len(branches) - 1
            if variables > max_variables:
                raise TemplateBudgetExceeded('candidate variable budget exceeded')
            fresh = len(self.branches) + 1
            self.branches[fresh] = branches
            self.levels[fresh] = level
            memo[key] = fresh
            return fresh

        try:
            self.root = visit(domain.node, ())
        finally:
            memo.clear()
            visit = None
        for node in sorted(self.branches):
            for a in sorted(self.branches[node])[1:]:
                self.features[node, a] = len(self.features)
        self.variables = len(self.features)
        self.window = (start, width, stop)


def construct(n, max_variables=2000, max_solves=2000, output=None, order='early', modular=False):
    if order not in ('early', 'cost', 'shortlist'):
        raise ValueError('order must be early, cost, or shortlist')
    started = time.perf_counter()
    diagram, domain = catalan_domain(n, color=0)
    root = (n,) + (0,) * (n - 1)
    solves = peak_variables = peak_nodes = product_edges = constructed = rejected = 0
    peak_candidate_pool_nodes = 0
    modular_passes = exact_passes = 0

    def emit(stage, **data):
        print(json.dumps(dict(stage=stage, **data)), flush=True)

    def finish(stage, **data):
        result = dict(stage=stage, n=n, order=order, modular=modular,
                      solves=solves, modular_passes=modular_passes, exact_passes=exact_passes,
                      constructed=constructed,
                      rejected_by_budget=rejected, peak_variables=peak_variables,
                      peak_nodes=peak_nodes, peak_candidate_pool_nodes=peak_candidate_pool_nodes,
                      total_product_edges=product_edges,
                      peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      seconds=time.perf_counter() - started, **data)
        print(json.dumps(result), flush=True)
        return result

    def solve(template, countdown=False):
        nonlocal solves, product_edges, peak_variables, peak_nodes, modular_passes, exact_passes
        if solves >= max_solves:
            raise TemplateBudgetExceeded('solve budget exceeded')
        solves += 1
        peak_variables = max(peak_variables, template.variables)
        peak_nodes = max(peak_nodes, len(template.branches))
        if modular:
            modular_passes += 1
            system, stats = template.equations(countdown=countdown, system_factory=PrimeSystem)
            product_edges += stats['product_edges']
            if (not countdown and system.certifies_full_rank()) or (
                    countdown and system.certifies_rational_inconsistency()):
                return system
        exact_passes += 1
        system, stats = template.equations(countdown=countdown)
        product_edges += stats['product_edges']
        return system

    def attempt(template):
        invariants = solve(template)
        if len(invariants.pivots) < template.variables:
            values, count = combined_invariant(invariants, n)
            expr, _ = template.instantiate(values)
            chosen, work = select_value(diagram, expr, diagram.evaluate(expr, root))
            size = diagram.stats(chosen)['cardinality']
            assert 0 < size < template.cardinality
            emit('restricted', cardinality=size, basis_count=count,
                 window=getattr(template, 'window', None), variables=template.variables,
                 nodes=len(template.branches), level_set_subproblems=work)
            return 'restricted', chosen
        countdown = solve(template, countdown=True)
        if countdown.inconsistent:
            return None, None
        expr, scale = template.instantiate(countdown.solution())
        assert scale == 1
        expr = diagram.shift(expr, -diagram.evaluate(expr, root))
        p = template.cardinality
        midpoint, work = None, 0
        if p % 2 == 0:
            chosen, work = select_value(diagram, expr, p // 2)
            assert chosen is not None and diagram.stats(chosen)['cardinality'] == 1
            midpoint = first_state(diagram, chosen)
        assert diagram.verify(expr, p, midpoint)
        if output:
            save(output, diagram, expr, p, midpoint)
        epsilon = int(midpoint is not None and height(midpoint) == 1)
        return 'solved', dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1,
                              certificate_nodes=diagram.stats(expr)['nodes'],
                              midpoint_subproblems=work, window=getattr(template, 'window', None))

    iteration = 0
    try:
        while solves < max_solves:
            base = SelectiveTemplate(diagram, domain)
            cardinality = base.cardinality
            emit('domain', iteration=iteration, cardinality=cardinality, variables=base.variables)
            if base.variables > max_variables:
                return finish('variable_limit', cardinality=cardinality)
            status, result = attempt(base)
            seen = {base.signature()}
            if status is None and order == 'shortlist':
                # A fixed, length-independent family motivated by the first
                # bounded searches. It is a heuristic, not an unsat-core rule.
                specs = [(j, 1, j + 2) for j in range(n - 2)]
                specs += [(0, k, k + 2) for k in range(2, n - 2)]
                specs += [(j, 1, n - 1) for j in range(n - 2)]
                for spec in specs:
                    try:
                        template = WindowTemplate(diagram, domain, *spec, max_variables)
                    except TemplateBudgetExceeded:
                        rejected += 1
                        continue
                    constructed += 1
                    peak_variables = max(peak_variables, template.variables)
                    peak_nodes = max(peak_nodes, len(template.branches))
                    peak_candidate_pool_nodes = max(peak_candidate_pool_nodes, len(template.branches))
                    key = template.signature()
                    if key in seen:
                        continue
                    seen.add(key)
                    status, result = attempt(template)
                    if status:
                        break
                emit('shortlist', iteration=iteration, solves=solves, status=status)
            if status is None:
                for width in range(1, max(1, n-2)):
                    def generate():
                        nonlocal rejected, constructed, peak_variables, peak_nodes
                        for stop in range(width + 1, n):
                          for start in range(stop - width):
                            try:
                                template = WindowTemplate(diagram, domain, start, width, stop, max_variables)
                            except TemplateBudgetExceeded:
                                rejected += 1
                                continue
                            constructed += 1
                            peak_variables = max(peak_variables, template.variables)
                            peak_nodes = max(peak_nodes, len(template.branches))
                            key = template.signature()
                            if key not in seen:
                                seen.add(key)
                                yield template
                    candidates = generate()
                    if order == 'cost':
                        candidates = list(candidates)
                        peak_candidate_pool_nodes = max(peak_candidate_pool_nodes,
                                                        sum(len(t.branches) for t in candidates))
                        candidates.sort(key=lambda t: (t.variables, len(t.branches), t.window))
                    evaluated = 0
                    for template in candidates:
                        evaluated += 1
                        if order != 'cost':
                            peak_candidate_pool_nodes = max(peak_candidate_pool_nodes, len(template.branches))
                        status, result = attempt(template)
                        if status:
                            break
                    if order != 'cost':
                        candidates.close()
                    emit('search', iteration=iteration, width=width,
                         candidates=evaluated, solves=solves, status=status)
                    if status:
                        break
                if status is None:
                    return finish('stalled', cardinality=cardinality)
            if status == 'solved':
                return finish('solved', **result)
            domain = result
            diagram.collect(domain)
            iteration += 1
    except TemplateBudgetExceeded:
        return finish('solve_limit')
    return finish('solve_limit')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('n', type=int)
    parser.add_argument('--max-variables', type=int, default=2000)
    parser.add_argument('--max-solves', type=int, default=2000)
    parser.add_argument('--output')
    parser.add_argument('--order', choices=['early', 'cost', 'shortlist'], default='early')
    parser.add_argument('--modular', action='store_true', help='use one-sided prime-field rank certificates')
    args = parser.parse_args()
    construct(args.n, args.max_variables, args.max_solves, args.output, args.order, args.modular)


if __name__ == '__main__':
    main()
