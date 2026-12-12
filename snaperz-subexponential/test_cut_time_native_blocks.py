import unittest

from controlled_peak import positions
from cut_time_excursions import letter
from cut_time_native_blocks import compile_plan, expand, pack
from defect_front import front
from mass_prefix import project
from native_arch import adjacent, graphs
from particle_arch import rotate
from snaperz import states, sweep
from two_cut import contacts


def orbit(x):
    rows = []
    y = x
    while True:
        rows.append(y)
        y = sweep(y)
        if y == x:
            return rows


def motion(rows, rank):
    r = [positions(x)[rank-1] for x in rows]
    return "".join({-1: "U", 0: "J", 1: "D"}[b-a] for a, b in zip(r, r[1:] + r[:1]))


class NativeBlockTests(unittest.TestCase):
    def test_graph_edges(self):
        edges = 0
        for g in graphs().values():
            for i, w in enumerate(g.words[1:], 1):
                if "J" not in w:
                    continue
                plan = compile_plan(pack(w))
                for j, t in g.rows[i]:
                    v = rotate(g.words[j], t)
                    self.assertTrue(plan.accepts(v))
                    edges += 1
                    if "J" not in v:
                        self.assertEqual(expand(plan.terminal()[0]), v)
        self.assertEqual(edges, 714)

    def test_free_choices(self):
        for g in graphs().values():
            for w in g.words[1:]:
                if "J" not in w:
                    continue
                plan = compile_plan(pack(w))
                slots = plan.blocks.slots
                if slots > 5:
                    continue
                count = 0
                for mask in range(1 << slots):
                    v = expand(plan.blocks.pattern)
                    for i in range(slots):
                        v = v.replace("XY", "DU" if mask >> i & 1 else "JJ", 1)
                    v = rotate(v, -plan.phase)
                    if plan.accepts(v):
                        count += 1
                        self.assertTrue(adjacent(w, v))
                self.assertEqual(count, plan.candidates_mod(101))

    def test_true_profiles(self):
        for n in range(4, 11, 2):
            seen = set()
            for x in states(n):
                if x in seen or front(x) is not None:
                    continue
                rows = orbit(x)
                seen.update(rows)
                covered = 0
                for y in rows:
                    covered |= contacts(y)
                if covered != (1 << (n+1))-1:
                    continue
                for m in range(2, n, 2):
                    w, v = motion(rows, m), motion(rows, m+2)
                    plan = compile_plan(pack(w))
                    self.assertTrue(plan.accepts(v))
                    u = [project(y, m+1) for y in rows]
                    actual = "".join("FDUJ"[letter(y, z)] for y, z in zip(u, u[1:] + u[:1]))
                    self.assertEqual(expand(plan.odd()), actual)

    def test_packed(self):
        for n in range(4, 23, 2):
            rows = orbit((n,) + (0,)*(n-1))
            plan = compile_plan(pack(motion(rows, n-2)))
            last, count = plan.terminal()
            self.assertEqual(expand(last), motion(rows, n))
            self.assertEqual(count, sum(x[-1] for x in rows))

    def test_huge_arch(self):
        h = 10**120
        # The primitive motion U (UD)^t D stays at positive height inside.
        w = pack("JJDU").then(pack("UD").repeat(h-1)).then(pack("DU"))
        plan = compile_plan(w)
        self.assertEqual(plan.blocks.slots, h)
        self.assertEqual(plan.candidates_mod(97), (pow(2, h, 97)-1) % 97)
        last, count = plan.terminal()
        self.assertEqual(count, h)
        self.assertEqual(last.length, 2*h+4)
        self.assertEqual(last.count(1), h+2)

    def test_reject(self):
        for w in ("", "DDUU", "JJJJ", "JDUJDU", "JJDUF", "JJDUDUDU"):
            with self.assertRaises(ValueError):
                compile_plan(pack(w))
