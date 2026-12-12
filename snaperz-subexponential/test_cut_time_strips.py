import unittest
from itertools import product

from cut_time_strips import PATTERNS, certificate, split


def admissible(words, i, j):
    if any("J" not in w[i:j] for w in words):
        return True
    return any(words[-1][i:j] in s*((j-i)//len(s)+2) for s in PATTERNS)


class StripTests(unittest.TestCase):
    def test_components(self):
        sizes, components, loops = certificate()
        self.assertEqual(sizes, [(1, 10), (6, 44), (10, 54), (13, 57), (14, 46),
                                 (16, 51), (19, 59), (23, 66), (25, 73)])
        self.assertEqual(components, 16)
        self.assertEqual(loops, {"A": 3, "B": 1, "BF": 3, "C": 3, "G": 1})

    def test_greedy(self):
        for letters in product("JUD", repeat=6):
            w = "".join(letters)
            words = ["JJJJJJ"]*9 + ["UUJJDJ", w]
            best = [0]
            for j in range(1, len(w)+1):
                best.append(1+min(best[i] for i in range(j) if admissible(words, i, j)))
            pieces = list(split(words))
            self.assertEqual(len(pieces), best[-1])
            for i, j, label in pieces:
                if isinstance(label, str):
                    self.assertTrue((label*6).startswith(w[i:j]))
                else:
                    self.assertNotIn("J", words[label][i:j])

    def test_powers(self):
        for s in PATTERNS:
            n = len(s)*300
            word = (s*302)[3:n+3]
            self.assertEqual(len(list(split(["J"*n]*10+[word]))), 1)


if __name__ == "__main__":
    unittest.main()
