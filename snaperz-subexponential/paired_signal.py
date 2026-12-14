"""Count an even packed lap by separate target and control histories."""

from local_history import Predictor, Work
from local_history_words import Words
from paired_layers import masks, step


# A missing projection compares equal to another missing projection.
OFF = None


class Channel(Predictor):
    """Grammar for one history and its letterwise projections."""

    def __init__(self, words, fields):
        super().__init__(words)
        self.fields = [0]*fields

    def put(self, record):
        super().put(record)
        self.fields = [self.words.join(node, self.words.letter(letter))
                       for node, letter in zip(self.fields, record)]

    def copy(self, start, length):
        super().copy(start, length)
        self.fields = [self.words.join(node, self.words.slice(node, start, start+length))
                       for node in self.fields]


def records(m, old, new, phase):
    """Target, control and central prefix records for one paired step."""
    a, b = old << 1, new << 1
    frame = {}
    for i in range(-1, 3*m):
        if i%2 != phase:
            frame['E', i] = (OFF,)*6
            frame['F', i] = (OFF,)*2
            continue
        x, y = (a >> (i+1)) & 1, (a >> (i+2)) & 1
        xx, yy = (b >> (i+1)) & 1, (b >> (i+2)) & 1
        c = int(i >= 1 and (a >> (i-1)) & 3 != 0)
        q = abs(x-yy) - abs(x-xx)
        frame['E', i] = (x, y, xx, yy, x | y, q)
        frame['F', i] = (c, q)
    prefix = (1 << m)-1
    count = (old & prefix).bit_count()
    after = (new & prefix).bit_count()
    frame['B'] = (count, after, after-count, phase)
    return frame


class Paired:
    def __init__(self):
        self.words = Words()
        self.work = Work()
        self.histories = {}

    def agree(self, starts, length, first):
        """First wrong record index, or the whole proposed length."""
        w, hs = self.words, self.histories
        if any(w.at(h.data, starts[k]) != first[k] for k, h in hs.items()):
            return 0
        m = self.m
        good = length

        def compare(a, i, b, j, delay=0):
            nonlocal good
            if good > delay:
                good = delay+w.common(hs[a].fields[i], starts[a],
                                      hs[b].fields[j], starts[b]+delay, good-delay)

        for i in range(-1, 3*m):
            key = 'E', i
            compare(key, 5, ('F', i), 1)
            if i >= 1:
                compare(('E', i-2), 4, ('F', i), 0)
            if i < 3*m-1:
                neighbor = 'E', i+1
                compare(key, 3, neighbor, 0, 1)
                compare(neighbor, 2, key, 1, 1)
            if good <= 1:
                return good
        compare('B', 1, 'B', 0, 1)
        # The prefix changes only at this cut, with the same signed amount.
        edge = 'E', m-1
        if good:
            good = w.common(hs['B'].fields[2], starts['B'],
                            hs['B'].fields[2], starts[edge], good)
        return good

    def tape(self, t):
        """The output of row t+1, from certified target records."""
        phase = (self.m-1+t)%2
        result = 0
        for i in range(-1, 3*self.m):
            if i%2 == phase:
                edge = self.histories['E', i]
                _, _, x, y, _, _ = self.words.at(edge.data, t)
                result |= (x+2*y) << (i+1)
        return result >> 1

    def packed(self, n):
        if type(n) is not int or n < 2 or n%2:
            raise ValueError("use a positive even width")
        self.__init__()
        self.m = m = n//2
        w, work = self.words, self.work
        root = x = (1 << m)-1
        schedule = masks(m)
        hs = self.histories
        for i in range(-1, 3*m):
            hs['E', i] = Channel(w, 6)
            hs['F', i] = Channel(w, 2)
        hs['B'] = Channel(w, 4)
        elapsed = 0
        while True:
            phase = (m-1+elapsed)%2
            y = step(x, schedule[phase])
            if y == root and elapsed%2:
                break
            frame = records(m, x, y, phase)
            work.rounds += 1
            trials = {key: h.propose() for key, h in hs.items()}
            if all(trials.values()):
                starts = {key: c.start for key, c in trials.items()}
                limit = min(c.length for c in trials.values())
                good = self.agree(starts, limit, frame)
                if good:
                    for key, h in hs.items():
                        h.copy(starts[key], good)
                    elapsed += good
                    work.copied += good
                    work.longest = max(work.longest, good)
                    x = self.tape(elapsed-1)
                    if good == limit:
                        continue
                    phase = (m-1+elapsed)%2
                    y = step(x, schedule[phase])
                    if y == root and elapsed%2:
                        break
                    frame = records(m, x, y, phase)
                work.conflicts += 1
            for key, h in hs.items():
                h.put(frame[key])
            work.literals += 1
            elapsed += 1
            x = y
        p = elapsed+1
        q = p//2
        epsilon = (q%2) & (self.tape(q-1) >> (3*m-3))
        return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
