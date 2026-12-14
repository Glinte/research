"""Count a packed lap using a projected orbit and a compressed suffix input."""

import argparse
from typing import NamedTuple

from carry_return_activation import piles
from defect_front import front
from local_history_words import Words
from rank_cover import step
from rank_merge import Merge


def letter(old, new, i):
    """U left, D right, J blocked by a tie, F free stay."""
    if new[i] < old[i]:
        return 'U'
    if new[i] > old[i]:
        return 'D'
    return 'J' if i and new[i-1] == old[i] else 'F'


def project(row, m):
    """Native projection with rank m rounded to the parity of the right cell."""
    if not 2 <= m <= len(row) or m % 2:
        raise ValueError("use an even projection width")
    state = piles(row)
    if front(state) is not None:
        raise ValueError("use a row in an alternating even sector")
    last = row[m-1]
    return row[:m-1]+(last+((last-state[0]) % 2),)


class Reply(NamedTuple):
    ticks: int
    tail: tuple
    parity: int = 0
    stop: str = ''

    def then(self, other):
        return Reply(self.ticks+other.ticks, other.tail, self.parity ^ other.parity,
                     other.stop)


class Shadow(Merge):
    """Keep the first m-1 positions. The m-th position in a forecast may differ."""

    def __init__(self):
        super().__init__()
        self.words = Words()
        self.frames_read = {}
        self.powers_read = {}
        self.replies = {}
        self.failures = 0
        self.longest = 0

    def _frame_word(self, x, ticks, i):
        """One rank through a certified part of the very first cover."""
        if not ticks:
            return 0
        key = x, ticks, i
        if key in self.frames_read:
            return self.frames_read[key]
        frame = next(f for f in reversed(self.frames[x]) if f.prefix.ticks <= ticks)
        if frame.prefix.ticks == ticks:
            before = self._read(x, ticks-1).end
            last = self.words.letter(letter(before, frame.prefix.end, i))
            word = self.words.join(self._frame_word(x, ticks-1, i), last)
        else:
            part = next(p for p in reversed(frame.parts) if p.start <= i)
            birth = part.birth.ticks
            earlier = self._frame_word(x, birth, i)
            later = self.signal(part.row, ticks-birth, i-part.start)
            word = self.words.join(earlier, later)
        self.frames_read[key] = word
        return word

    def _power_word(self, x, level, i):
        key = x, level, i
        if key not in self.powers_read:
            if not level:
                word = self._frame_word(x, self.cache[x][0].ticks, i)
            else:
                y = self.cache[x][level-1].end
                word = self.words.join(self._power_word(x, level-1, i),
                                       self._power_word(y, level-1, i))
            self.powers_read[key] = word
        return self.powers_read[key]

    def signal(self, x, ticks, i):
        """Read a certified driver as an AVL grammar without expanding its ticks."""
        if not ticks:
            return 0
        if len(x) == 1:
            word = 0
            for b in bin(ticks)[2:]:
                word = self.words.join(word, word)
                if b == '1':
                    word = self.words.join(word, self.words.letter('F'))
            return word
        self._known(x, ticks, None)
        out = 0
        while ticks and x in self.cache:
            level = len(self.cache[x])-1
            while level >= 0 and self.cache[x][level].ticks > ticks:
                level -= 1
            if level < 0:
                break
            out = self.words.join(out, self._power_word(x, level, i))
            run = self.cache[x][level]
            x = run.end
            ticks -= run.ticks
        return self.words.join(out, self._frame_word(x, ticks, i))

    def apply(self, word, tail, terminal, binary=False):
        """Read through a packed return, or up to but excluding a wrong prediction."""
        if not word:
            return Reply(0, tail)
        key = word, tail, terminal, binary
        if key not in self.replies:
            pair = self.words.children[word]
            if pair:
                left, right = pair
                result = self.apply(left, tail, terminal, binary)
                if not result.stop:
                    result = result.then(self.apply(right, result.tail, terminal, binary))
            else:
                move = self.words.value[word]
                next_site = tail[0]+(move == 'D')-(move == 'U')
                if binary:
                    # tail[0] is the virtual rank m, tail[1] the true one.
                    assert move in ('U', 'D') and tail[0]-tail[1] in (0, 1)
                    fault = move == 'D' and tail[0] > tail[1]
                    head = min(tail[0], next_site)
                else:
                    fault = move in ('D', 'J') and (move == 'J') != (tail[0] == tail[1])
                    head = next_site
                if fault:
                    result = Reply(0, tail, 0, 'fault')
                else:
                    after = (next_site,)+step((head,)+tail[1:])[1:]
                    result = Reply(1, after, int(terminal > 0 and after[-1] == terminal),
                                   'root' if terminal and not after[-1] else '')
            self.replies[key] = result
        return self.replies[key]

    def forecast(self, row, m, cap, *, stop_at_root=True, binary=False):
        """Correct output, length and parity before a possible fault at the next tick."""
        if not 2 <= m <= len(row) or cap < 0:
            raise ValueError("use a valid retained width and nonnegative cap")
        x = project(row, m) if binary else row[:m]
        index = m-1 if binary else m-2
        tail = (x[index],)+row[m-1:]
        terminal = len(row)-1 if stop_at_root else 0
        horizon = min(cap, 16)
        while True:
            pending = self._pending(x, horizon)
            known = horizon if pending is None else pending.ticks-1
            result = self.apply(self.signal(x, known, index), tail, terminal, binary)
            if result.stop or known == cap:
                prefix = self._read(x, result.ticks).end
                assert prefix[index] == result.tail[0]
                self.longest = max(self.longest, result.ticks)
                return result._replace(tail=prefix[:-1]+result.tail[1:])
            if pending is None:
                horizon = min(cap, 2*horizon)
            else:
                # Check the joining tick before charging its new components.
                before = self._read(x, known).end
                move = self.words.letter(letter(before, step(before), index))
                check = self.apply(move, result.tail, terminal, binary)
                if check.stop == 'fault':
                    self.longest = max(self.longest, known)
                    return result._replace(tail=before[:-1]+result.tail[1:], stop='fault')
                self._merge(pending)

    def packed(self, n, m=None):
        """By default keep all but two particles in the smaller system."""
        if type(n) is not int or n < 1:
            raise ValueError("use a positive width")
        if n == 1:
            return super().packed(n)
        if m is None:
            m = max(2, n-2)
        if type(m) is not int or not 2 <= m <= n:
            raise ValueError("use 2 <= m <= n")
        # From the packed row the first n-1 steps reach the all-one phase.
        row = tuple(range(n))
        elapsed, parity = n-1, 1
        while row[-1]:
            result = self.forecast(row, m, 4**n-elapsed, binary=n%2 == m%2 == 0)
            elapsed += result.ticks
            parity ^= result.parity
            row = result.tail
            if result.stop == 'fault':
                self.failures += 1
                row = step(row)
                elapsed += 1
                parity ^= int(row[-1] == n-1)
            else:
                assert result.stop == 'root'
        return dict(period=elapsed, epsilon=parity, pulses=(1+parity)*elapsed-n+1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n", type=int)
    parser.add_argument("m", type=int)
    parser.add_argument("--compare", type=int, metavar="HORIZON")
    args = parser.parse_args()
    table = Shadow()
    if args.compare is None:
        print(table.packed(args.n, args.m))
    else:
        print(table.forecast(tuple(range(args.n)), args.m, args.compare, stop_at_root=False))
    print("faults longest keys rules replies", table.failures, table.longest, len(table.frames),
          len(table.words.size)-1, len(table.replies))
