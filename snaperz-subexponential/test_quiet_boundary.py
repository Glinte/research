"""Structural and compressed-word checks, independent of prefix replay."""

from itertools import product
import unittest

from scalar_counter import _advance
from snaperz import catalan_number, states
from quiet_boundary import (CapacityEvaluator, NoQuietBarrier, evaluate_quiet,
                            in_domain, input_extrema, is_quiet, quiet_cut)
from terminal_cap_blocks import WordProgram


def literal(root, letters):
    state, visits = list(root), 0
    for flux, required in letters:
        if required is not None and state[0] != required:
            return None
        visits += state[-1]
        state[0] += flux
        if state[0] < 0:
            return None
        _advance(state)
    return tuple(state), visits


class QuietBoundaryTests(unittest.TestCase):
    def test_suffix_domain_and_arbitrary_tail_factorization(self):
        for k in range(1,7):
            domain = [x[1:] for x in states(k+1)]
            self.assertEqual(len(domain), catalan_number(k+1))
            for u in domain:
                self.assertTrue(in_domain(u))
                for flux in range(-u[0], k-sum(u)+1):
                    short = literal(u, [(flux, None)])[0]
                    self.assertTrue(in_domain(short))
                    tail = (2,0,3)
                    right = literal(tail, [(0,None)])[0]
                    whole = literal(u+(0,)+tail, [(flux,None)])[0]
                    self.assertEqual(whole, short+(0,)+right)

    def test_quiet_characterization_and_binomial_memory(self):
        for width in range(1,8):
            for q in product((0,1,2), repeat=width):
                self.assertEqual(is_quiet(q), literal(q, [(0,None)])[0] == q)
        for d in range(6):
            for m in range(d+1):
                k = d+m
                roots = [q for q in product((0,1), repeat=k)
                         if (not q or q[0] == 0) and sum(q) == m
                         and is_quiet(q+(0,))]
                from math import comb
                self.assertEqual(len(roots), comb(d,m))
                for q in roots:
                    cut = quiet_cut(q+(0,0,8), d)
                    self.assertEqual(cut.prefix, q)
                    self.assertEqual(cut.quiet_states, len(roots))

    def test_toggle_and_long_compressed_padding(self):
        p = WordProgram()
        toggle = p.word((1,1,0,0,-2))
        idle, repeats = 10**100, 10**100+1
        pulse = p.concat(toggle, p.repeat(p.letter(0), idle))
        word = p.repeat(pulse, repeats)
        root = (0,0,1,0)+(0,1)*5000
        result = evaluate_quiet(p, word, root)
        self.assertEqual(input_extrema(p, word), (0,2))
        self.assertEqual(result.endpoint, (0,1,0)+root[3:])
        self.assertEqual(result.elapsed, (5+idle)*repeats)
        self.assertEqual(result.terminal_visits, result.elapsed)
        self.assertEqual(result.prefix_terminal_visits,
                         2*repeats + idle*(repeats//2))
        self.assertEqual(result.cut.width, 3)
        self.assertLess(result.work['leaf_sweeps'], 50)
        self.assertLess(result.work['summary_entries'], 10000)

    def test_three_state_quiet_cycle(self):
        fluxes = (1,1,0,1,0,1)+(0,)*30+(-4,)
        roots = ((0,0,0,0,1), (0,1,0,0,0), (0,0,1,0,0))
        p = WordProgram()
        pulse = p.word(fluxes)
        self.assertEqual(input_extrema(p, pulse), (0,4))
        for i, root in enumerate(roots):
            result = evaluate_quiet(p, pulse, root+(0,0,7))
            self.assertEqual(result.endpoint, roots[(i+1)%3]+(0,0,7))
            reference = literal(root, [(f, -f if f < 0 else None) for f in fluxes])
            self.assertEqual(reference, (result.endpoint[:5], result.prefix_terminal_visits))
            self.assertEqual(result.terminal_visits, 0)
        fixed = (0,0,0,1,0,0)
        self.assertEqual(evaluate_quiet(p,pulse,fixed).endpoint,fixed)

    def test_input_demands_and_zero_capacity(self):
        p = WordProgram()
        bad = p.concat(p.letter(0, required=0), p.word((1,1,0,0,-2)))
        self.assertIsNotNone(evaluate_quiet(p,bad,(0,0,1,0)))
        bad = p.concat(p.word((1,1)), p.letter(0, required=0))
        self.assertIsNone(evaluate_quiet(p,bad,(0,0,1,0)))
        bad = p.word((1,1,-2))
        self.assertIsNone(evaluate_quiet(p,bad,(0,0,1,0)))
        word = p.repeat(p.letter(0, required=0), 10**100)
        self.assertEqual(evaluate_quiet(p,word,(0,1,0)).endpoint,(0,1,0))
        self.assertIsNone(evaluate_quiet(p,p.word((-1,1)),(0,1,0)))
        with self.assertRaises(NoQuietBarrier):
            quiet_cut((0,100),1)
        with self.assertRaises(ValueError):
            quiet_cut((0,1,1,0),2)

    def test_capacity_excess_can_break_barrier(self):
        q = (0,1,0)
        self.assertEqual(quiet_cut(q,1).width,2)
        result = literal(q,[(1,None),(1,None),(0,None)])[0]
        self.assertEqual(result, (1,1,1))
        # The partial evaluator must reject excess mass, even at the endpoint.
        p = WordProgram()
        ev = CapacityEvaluator(p,2)
        word = p.word((1,1))
        self.assertIsNone(ev.summary(word,(0,1)))


if __name__ == '__main__':
    unittest.main()
