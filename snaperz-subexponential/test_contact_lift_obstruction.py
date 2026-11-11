from collections import Counter
import unittest

from contact_lattice import ContactLattice, contact_row
from contact_lattice_audit import classify_by_erasure
from contact_lift_obstruction import (CONTACT_RELATION, CONTROLLED_SIX,
    SILENT_EIGHT, LiftLimit, compile_lift, silent_product)
from controlled_peak import delete, lift
from mass_prefix import partial_sweep, project
from snaperz import states, sweep
from test_contact_lattice import determinant


def orbit(source):
    result, state = [], source
    while not result or state != source:
        if len(result) >= 100_000:
            raise RuntimeError('test orbit cap')
        result.append(state)
        state = sweep(state)
    return tuple(result)


class ContactLiftTests(unittest.TestCase):
    def test_genuine_erodible_states_but_deficient_controlled_contact_lattice(self):
        ordinary = orbit(CONTROLLED_SIX[0])
        self.assertEqual(len(ordinary), 16)
        self.assertEqual(tuple(ordinary[t] for t in (0, 1, 13, 14, 15)), CONTROLLED_SIX)
        self.assertTrue(classify_by_erasure(ordinary[0], Counter()))
        rows = []
        for t, state in enumerate(CONTROLLED_SIX):
            following = (partial_sweep if t == 1 else sweep)(state)
            self.assertEqual(following, CONTROLLED_SIX[(t + 1) % 5])
            mask = contact_row(state)
            row = [(mask >> k) & 1 for k in range(6)]
            self.assertEqual(sum(a*b for a, b in zip(row, CONTACT_RELATION)), 0)
            rows.append(row)
        self.assertTrue(all(any(row[k] for row in rows) for k in range(6)))
        self.assertEqual(abs(determinant([row[:5] for row in rows])), 1)
        extra = [(contact_row(ordinary[4]) >> k) & 1 for k in range(6)]
        self.assertEqual(abs(determinant(rows + [extra])), 1)

    def test_all_edges_against_independent_lifted_sweeps(self):
        words = [CONTROLLED_SIX]
        for n in range(1, 7):
            seen = set()
            for source in states(n):
                if source in seen:
                    continue
                word = orbit(source)
                seen.update(word)
                words.append(word)
        for word in words:
            graph = compile_lift(word)
            for node in graph.nodes:
                t, r = node
                upper = lift(word[t], r)
                expected = []
                for control, fn in (('A', sweep), ('P', partial_sweep)):
                    child, after_r = delete(fn(upper))
                    if child == word[(t + 1) % len(word)]:
                        expected.append((((t + 1) % len(word), after_r), control))
                self.assertEqual(graph.edges[node], tuple(expected))

    def test_recurrent_fibres_and_multiple_of_supplied_period(self):
        graph = compile_lift(CONTROLLED_SIX)
        self.assertEqual(len(graph.nodes), 16)
        self.assertEqual(sum(map(len, graph.edges.values())), 22)
        self.assertEqual(graph.cyclic_nodes, frozenset(((0,2),(1,3),(2,2),(3,1),(4,1))))
        self.assertFalse(graph.terminal_cyclic_nodes)
        self.assertFalse(compile_lift(CONTROLLED_SIX, upper_controls=('A',)).cyclic_nodes)
        # The width-one base is fixed, while its ordinary width-two lift
        # has period two. A fixed-point-only fibre test would miss it.
        graph = compile_lift(((1,),), upper_controls=('A',))
        self.assertEqual(graph.cyclic_nodes, frozenset(((0,0),(0,1))))
        self.assertTrue(graph.terminal_cyclic_nodes)
        for word in (CONTROLLED_SIX, ((1,),), orbit((3,0,0))):
            graph = compile_lift(word)
            recurrent = set()
            for start in graph.nodes:
                pending = [target for target, _ in graph.edges[start]]
                seen = set()
                while pending:
                    node = pending.pop()
                    if node == start:
                        recurrent.add(start)
                        break
                    if node not in seen:
                        seen.add(node)
                        pending.extend(target for target, _ in graph.edges[node])
            self.assertEqual(graph.cyclic_nodes, recurrent)

    def test_actual_erodible_completions_are_never_excluded(self):
        checked = 0
        work = Counter()
        for n in range(2, 9):
            seen = set()
            for source in states(n):
                if source in seen:
                    continue
                word = orbit(source)
                seen.update(word)
                erodible = classify_by_erasure(source, work)
                for m in range(1, n):
                    projected = tuple(project(state, m) for state in word)
                    graph = compile_lift(projected)
                    self.assertTrue(graph.cyclic_nodes)
                    for t, state in enumerate(word):
                        _, r = delete(project(state, m + 1))
                        self.assertIn((t, r), graph.cyclic_nodes)
                    if erodible:
                        self.assertTrue(graph.terminal_cyclic_nodes)
                    checked += 1
        self.assertGreater(checked, 500)

    def test_silent_realizations_with_arbitrary_catalan_suffix(self):
        word = orbit(SILENT_EIGHT)
        self.assertEqual(len(word), 5)
        self.assertTrue(all(state[-1] == 0 for state in word))
        self.assertEqual(tuple(project(state, 6) for state in word), CONTROLLED_SIX)
        for n in range(8):
            for suffix in states(n) if n else ((),):
                current = silent_product(suffix)
                tail = suffix
                for t in range(10):
                    self.assertEqual(current, word[t % 5] + tail)
                    self.assertEqual(project(current, 6), CONTROLLED_SIX[t % 5])
                    current, tail = sweep(current), sweep(tail)

    def test_caps_and_invalid_words_give_no_negative_verdict(self):
        for options in (dict(vertex_cap=0), dict(vertex_cap=15),
                        dict(operation_cap=0), dict(operation_cap=300)):
            with self.assertRaises(LiftLimit) as cm:
                compile_lift(CONTROLLED_SIX, **options)
            self.assertIn(str(cm.exception), ('vertex_cap', 'operation_cap'))
            self.assertNotIn('terminal_visiting_controlled_lift_possible', cm.exception.work)
        for word in ((), ((),), ((2,0), (1,)), ((1,0),), ((3,0,0), (1,2,0))):
            with self.assertRaises(ValueError):
                compile_lift(word)
        with self.assertRaises(ValueError):
            compile_lift(CONTROLLED_SIX, upper_controls=('unknown',))


if __name__ == '__main__':
    unittest.main()
