from collections import defaultdict
import random
import unittest

from carry_return_stacks import Recorder, Routes
from local_history_words import Words


def append(w, streams, emitted):
    for key, letter in emitted.items():
        streams[key] = w.join(streams.get(key, 0), w.letter(letter))


class RoutesTest(unittest.TestCase):
    def test_prefixes(self):
        random_source = random.Random(731)
        for size in (1, 2, 3, 5, 8, 11, 16):
            for _ in range(2):
                word = [random_source.randrange(size) for _ in range(34)]
                recorder = Recorder(size)
                w = Words()
                streams, counts = {}, defaultdict(int)
                expected = [({}, {})]
                for i, v in enumerate(word):
                    emitted = recorder.put(v, i)
                    append(w, streams, emitted)
                    for key in emitted:
                        counts[key] += 1
                    leaves = {(0, u): u for u in word[:i + 1]}
                    expected.append((dict(counts), {**recorder.last, **leaves}))
                reader = Routes(w, size, recorder.first, streams)
                for i, answer in enumerate(expected):
                    self.assertEqual(reader.select(i), answer)
                    if i % 7:
                        continue
                    # No symbols following the consumed prefixes are needed.
                    short = {key: w.slice(streams[key], 0, n) for key, n in answer[0].items()}
                    self.assertEqual(Routes(w, size, recorder.first, short).select(i), answer)

    def test_powers(self):
        pattern = (2, 0, 3, 1, 0, 0, 2)
        w, streams, recorder = Words(), {}, Recorder(4)
        for v in pattern:
            recorder.put(v)
        # For each source, order edges by their departure in a cyclic period.
        for k in (1, 2):
            for block in range(1 << (2 - k)):
                path = [v for v in pattern if v >> k == block]
                for a, b in zip(path, path[1:] + path[:1]):
                    append(w, streams, {(a, k): b})
        for key, word in streams.items():
            for _ in range(80):
                word = w.join(word, word)
            streams[key] = word
        reader = Routes(w, 4, recorder.first, streams)
        times = (1 << 79) + 71
        for tail in range(len(pattern)):
            selected = reader.select(len(pattern) * times + tail)
            for v in range(4):
                self.assertEqual(selected.lengths[v, 0],
                                 pattern.count(v) * times + pattern[:tail].count(v))
            self.assertEqual(selected.last[2, 0], pattern[tail - 1])


if __name__ == "__main__":
    unittest.main()
