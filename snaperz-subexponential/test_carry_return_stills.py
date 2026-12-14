"""Cross-check movement clocks against full ordinary particle histories."""

import unittest

from carry_return_stars import CENTER, FALL, HOLD, RESUME, RISE, SAME
from carry_return_stills import LONG, MARK, Move, Movements, Rung, Shape, Verify
from local_history_words import Words
from rank_history import D, F, J, U
from snaperz import reference_count, sweep
from test_carry_return_profiles import label, particles
from test_carry_return_stars import block


def trace(n, samples, laps=1):
    """Build letters from explicit timestamps, keeping the full particle paths."""
    row = (n,) + (0,)*(n-1)
    path, motions = [particles(row)], []
    while laps:
        row = sweep(row)
        before, after = path[-1], particles(row)
        path.append(after)
        motions.append([F] + [after[i]-before[i] or (J if before[i] == after[i-1] else F)
                              for i in range(1, n)])
        laps -= not after[-1]

    def gap(t, i):
        return min(2, path[t][i+1]-path[t][i]) if i+1 < n else 0

    def branch(t, i):
        p = path[t]
        return sum(all(a-p[a] > i-p[i] for a in range(i+1, j+1))
                   for j in samples if j > i)

    def group(i, start, stop, idle, run):
        if i+1 == n:
            return (), None, ()
        steps = {}
        bands = {}
        streak = 0
        ticks = range(max(0, start), stop)
        ties = sum(motions[t][i+1] == J for t in ticks)
        target = None
        for t in ticks:
            m = motions[t][i+1]
            if m == F:
                continue
            streak = streak+1 if m == J else 0
            v = label(path[t], i+1, samples)
            u = CENTER if m == U else v.count(v[0])-1
            if m == J and not idle:
                if target:
                    continue
                target = u, ties-run
                a = MARK+ties-run
            elif streak == 2:
                a = LONG
            elif streak > 2:
                band = bands.setdefault(u, [])
                if streak-2 > len(band):
                    band.append(0)
                band[streak-3] += 1
                continue
            else:
                a = branch(t, i+1) if m == U else CENTER if m == D else HOLD
            kind = SAME
            if t == start:
                kind = RISE if motions[t][i] == U else FALL if gap(t, i) == 1 else RESUME
            steps.setdefault(u, (kind, []))[1].append(a)
        parts = tuple((v, p._replace(last=HOLD) if p.last == LONG else p)
                      for v, p in block(steps))
        return parts, target, tuple((v, tuple(b)) for v, b in sorted(bands.items()))

    data = {}
    for i in range(1, n):
        seen = {}
        levels = {}
        previous = -1
        for t, moves in enumerate(motions):
            m = moves[i]
            if m not in (U, D):
                continue
            v = label(path[t], i, samples)
            key = i, v, 0
            idle = sum(motions[k][i] == F for k in range(previous+1, t))
            run = t-previous-1-idle
            delay, first = 0, False
            if v in seen:
                last = seen[v]
                if motions[last][i] == U and gap(last, i) == 2:
                    delay = previous-last+1
            if i > 1:
                first = v not in seen or any(motions[k][i-1] in (U, D)
                                             for k in range(seen[v]+1, t-run+1))
            complex_run = i > 1 and run and any(motions[k][i-1] == F for k in range(t-run, t+(m == D)))
            tag = (1 if complex_run else -1)*min(run, 2)
            steps, target, bands = group(i, previous, t, idle, run)
            c = Move(m, gap(t, i), gap(t+1, i), delay, branch(t, i), idle, first,
                     steps, tag, bands)
            data.setdefault(key, []).append(c)
            if run:
                left = None
                if not complex_run:
                    left = int(previous >= 0 and motions[previous][i] == D)-int(m == D)
                for q in range(1, run+1):
                    begin = q >= 2 and complex_run and (
                        (v, q) not in levels or any(motions[k][i-1] in (U, D)
                                                    for k in range(levels[v, q], t-run+1)))
                    levels[v, q] = t
                    d = Rung(Shape(tag, left, target), q < run, begin)
                    data.setdefault((i, v, q), []).append(d)
            previous = seen[v] = t
    return path, data


class VerifyTests(unittest.TestCase):
    def test_prefixes(self):
        for n in range(2, 12):
            for samples in ((), range(n), range(0, n, 2)):
                path, data = trace(n, samples)
                w = Words()
                check = Verify(w, samples)
                offers = {key: w.build(seq) for key, seq in data.items()}
                for t in set(range(min(4, len(path)))) | {len(path)//2, len(path)-2, len(path)-1}:
                    result = check.prefix(n, offers, t, exclude_return=False)
                    self.assertIsNotNone(result, (n, t, samples))
                    self.assertEqual(result.positions, path[t])
                self.assertIsNone(check.prefix(n, offers, len(path)-1))

    def test_discovery(self):
        copies = 0
        self.assertEqual(Movements().packed(1), reference_count(1))
        for n in range(2, 13):
            for samples in ((), range(n), range(0, n, 2)):
                table = Movements()
                self.assertEqual(table.packed(n, samples), reference_count(n))
                copies += table.work.copied
                path, data = trace(n, samples)
                w = table.words
                for key, seq in data.items():
                    i, v, q = key
                    if v == label(path[-2], i, samples) and path[-2][i] != path[-1][i]:
                        run = 0
                        while path[-3-run][i] == path[-2][i]:
                            run += 1
                        if q <= run:
                            seq = seq[:-1]
                    x = table.histories[key].data if key in table.histories else 0
                    self.assertTrue(w.equal(x, w.build(seq)), (n, samples, key))
        self.assertGreater(copies, 0)

    def test_bad_letters(self):
        for n in range(2, 6):
            w = Words()
            check = Verify(w, range(n))
            path, data = trace(n, range(n))
            offers = {key: w.build(seq) for key, seq in data.items()}
            for key, seq in data.items():
                for j, c in enumerate(seq):
                    if key[2]:
                        changed = [c._replace(more=not c.more),
                                   c._replace(shape=c.shape._replace(tag=0))]
                    else:
                        changed = [c._replace(first=not c.first), c._replace(tag=c.tag-1),
                                   c._replace(branch=c.branch+1), c._replace(idle=c.idle+1),
                                   c._replace(after=(c.after+1) % 3), c._replace(move=-c.move),
                                   c._replace(right=(c.right+1) % 3), c._replace(delay=c.delay+1)]
                        if c.block:
                            changed.append(c._replace(block=()))
                    for d in changed:
                        bad = {**offers, key: w.build(seq[:j]+[d]+seq[j+1:])}
                        self.assertIsNone(check.prefix(n, bad, len(path)-1, False),
                                          (n, key, j, c, d))

    def test_long_grammar(self):
        n = 5
        samples = range(n)
        w = Words()
        check = Verify(w, samples)
        path, data = trace(n, samples)
        _, both = trace(n, samples, laps=2)
        repeated = {key: w.build(both[key][len(seq):]) for key, seq in data.items()}
        for _ in range(22):
            repeated = {key: w.join(x, x) for key, x in repeated.items()}
        offers = {key: w.join(w.build(seq), repeated[key]) for key, seq in data.items()}
        p = len(path)-1
        result = check.prefix(n, offers, p*((1 << 22)+1)-2, False)
        self.assertEqual(result.positions, path[-3])

    def test_swapped_thresholds(self):
        # Both selected moves have the same endpoints and run tag. Swapping
        # their continuation bits preserves the nesting and total duration.
        path, data = trace(6, ())
        w = Words()
        check = Verify(w, ())
        key = 1, (1,), 2
        a, b = data[key][:2]
        self.assertEqual(a.shape, b.shape)
        self.assertNotEqual(a.more, b.more)
        data[key][:2] = b, a
        bad = {k: w.build(seq) for k, seq in data.items()}
        self.assertIsNone(check.prefix(6, bad, len(path)-1, False))

    def test_idle_groups(self):
        n = 13
        path, data = trace(n, ())
        w = Words()
        check = Verify(w, ())
        offers = {key: w.build(seq) for key, seq in data.items()}
        self.assertEqual(check.prefix(n, offers, len(path)-1, False).positions, path[-1])
        errors = {}
        for key, seq in data.items():
            for j, c in enumerate(seq):
                if key[2] >= 2 and c.shape.tag == 2:
                    errors[c.first] = key, j, c._replace(first=not c.first)
                elif not key[2] and c.bands:
                    errors["missing"] = key, j, c._replace(bands=())
        self.assertEqual(set(errors), {False, True, "missing"})
        for key, j, replacement in errors.values():
            seq = data[key]
            bad = {**offers, key: w.build(seq[:j]+[replacement]+seq[j+1:])}
            self.assertIsNone(check.prefix(n, bad, len(path)-1, False))
        # A partial group can have only the first few runs at a threshold.
        for t in range(1, len(path)-1):
            if any(path[t][i] == path[t-1][i] == path[t][i-1] and
                   path[t][i-1] >= path[t][i-2]+2 for i in range(2, n)):
                self.assertEqual(check.prefix(n, offers, t).positions, path[t])
