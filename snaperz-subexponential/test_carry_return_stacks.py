from collections import defaultdict
import random
import unittest

from carry_return_stacks import Inconsistent, Recorder, Routes, verify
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


def encode(w, size, path):
    rec = Recorder(size)
    streams = {}
    for value, v in enumerate(path):
        append(w, streams, rec.put(v, value))
    return rec.first, streams


class VerificationTest(unittest.TestCase):
    def test_extend(self):
        for size in (1, 2, 3, 5, 8):
            w = Words()
            random_source = random.Random(731 + size)
            path = [random_source.randrange(size) for _ in range(35)]
            first, streams = encode(w, size, path)
            rec = Recorder(size)
            for i, v in enumerate(path):
                view = verify(w, size, first, streams, i)
                self.assertEqual(view.recorder.put(v, i), rec.put(v, i))
            verify(w, size, first, streams, len(path))
            with self.assertRaises(Inconsistent):
                verify(w, size, first, streams, len(path) + 1)

    def test_single_changes(self):
        path = (0, 1, 2, 3, 0, 2, 1, 1, 2, 3, 2, 0, 1, 2, 1)
        w = Words()
        first, streams = encode(w, 4, path)

        def mutations(visit):
            for field in ("previous", "delayed", "crossings"):
                for j, current in enumerate(getattr(visit, field)):
                    for replacement in ((((-1, -1), (-1, -1)), ((1, 0), (0, 1)))
                                        if field == "crossings" else (-1, 0, 1, 2, 3)):
                        if replacement != current:
                            values = list(getattr(visit, field))
                            values[j] = replacement
                            yield visit._replace(**{field: tuple(values)})

        for key, word in streams.items():
            n = w.size[word]
            for i in range(n):
                old = w.at(word, i)
                changes = set(range(4)) - {old} if key[1] else mutations(old)
                for replacement in changes:
                    test = streams.copy()
                    test[key] = w.join(w.slice(word, 0, i),
                                       w.join(w.letter(replacement), w.slice(word, i+1, n)))
                    with self.assertRaises(Inconsistent, msg=(key, i, old, replacement)):
                        verify(w, 4, first, test, len(path))

    def test_three_run_paths(self):
        for q in (4, 7):
            periods = (q, q + 1, 2 * q + 1)
            rec = Recorder(3)
            words = defaultdict(list)
            for turn in range(1, periods[0] * periods[1] * periods[2] + 1):
                for v, r in enumerate(periods):
                    for duplicate in range(1 + (turn % r == 0)):
                        record = rec.put(v, v)[v, 0]
                        if turn > 2:
                            words[v, duplicate].append(record)
            self.assertEqual(len(words), 6)
            self.assertTrue(all(len(set(records)) == 1 for records in words.values()))

    def test_compressed_repetition(self):
        path = (3, 4, 1, 2, 0, 1, 2, 3, 1, 3, 4, 0)
        w, rec = Words(), Recorder(5)
        streams, repeated = {}, {}
        # The crossing markers have settled after one full repetition.
        for v in path:
            append(w, streams, rec.put(v))
        for v in path:
            append(w, repeated, rec.put(v))
        for key, word in repeated.items():
            for _ in range(14):
                word = w.join(word, word)
            streams[key] = w.join(streams.get(key, 0), word)
        count = len(path) * ((1 << 14) + 1)
        view = verify(w, 5, rec.first, streams, count)
        self.assertEqual(view.recorder.put(3), rec.put(3))


if __name__ == "__main__":
    unittest.main()
