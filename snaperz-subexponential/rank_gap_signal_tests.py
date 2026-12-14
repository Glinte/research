"""Check the packed gain reflection and all interval decodings on small laps."""

import unittest

from rank_window_arcs import packed


def encode(word):
    # The initial root has no simultaneous left and center occupancy.
    units = []
    for s, u, hit in word:
        if hit:
            gain, length = units[-1]
            units[-1] = gain, length+1
        else:
            units.append((s and u, 0))
    return units


def fold(units):
    return [(e, b, bool(units[-i-1][1])) for i, (e, b) in enumerate(units)]


def decode(units, s, last_u):
    word = []
    for gain, length, birth in units:
        word.append((s, gain, False))
        for i in range(length):
            word.append((True, i+1 < length, True))
        s = not length and (s or birth)
    for i in reversed(range(len(word))):
        s, u, hit = word[i]
        if s:
            last_u = u
        else:
            word[i] = False, last_u, hit
    return word


class SignalTests(unittest.TestCase):
    def test_even_masks(self):
        for n in range(2, 25, 2):
            rows = list(reversed([set(row) for row in packed(n)]))
            for j in range(n):
                masks = [(j-1 in r and j in r, j in r and j+1 in r) for r in rows]
                for t, (left, right) in enumerate(masks):
                    s = right if (t+j) % 2 else left or masks[(t+1) % len(rows)][1]
                    self.assertEqual(s, j in rows[t])

    def test_packed(self):
        for n in range(1, 25):
            rows = list(reversed([set(row) for row in packed(n)]))
            for j in range(1, n):
                word = [(j in r, j+1 in r, j-1 in r and j in r) for r in rows]
                units = encode(word)
                marked = fold(units)
                self.assertEqual([e for e, b in units[1:]],
                                 [e for e, b in units[:0:-1]])
                offsets = [0]
                for e, b, birth in marked:
                    t = offsets[-1]
                    self.assertEqual(birth, not word[t][0] and word[(t+1) % len(word)][0])
                    self.assertLessEqual(b, n)
                    offsets.append(t+1+b)
                self.assertEqual(decode(marked, word[0][0], word[-1][1]), word)
                if n <= 10:
                    for i in range(len(units)):
                        for k in range(i+1, len(units)+1):
                            old = word[offsets[i]:offsets[k]]
                            self.assertEqual(decode(marked[i:k], old[0][0], old[-1][1]), old)


if __name__ == "__main__":
    unittest.main()
