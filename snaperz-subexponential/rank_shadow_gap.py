"""Transfer a period and terminal count across one balanced match. See rank-shadow-gap.md."""

import argparse
from dataclasses import dataclass
import json
import subprocess

from crossing_duality import retiming_word
from reflection_bridge import contact_reflection_diagonal
from snaperz import sweep


@dataclass(frozen=True)
class Totals:
    period: int
    visits: int

    def count(self, width):
        parity = self.visits % 2
        return dict(period=self.period, epsilon=parity, pulses=(1+parity)*self.period-width+1)


def front(width, ticks, stop):
    """Read the packed trajectory through ticks and exclude any return through stop."""
    if width < 2 or not 1 <= ticks <= stop:
        raise ValueError("use a positive prefix at width at least two")
    root = x = (width,)+(0,)*(width-1)
    bits = [0]
    for i in range(1, stop+1):
        x = sweep(x)
        if x == root:
            raise ValueError("checkpoint too late for the reflection test")
        if i <= ticks:
            bits.append(x[-1])
            row = x
    return row, bits


def closed_tail(v, g):
    """Test A^(g-1) v = Dv and count terminal hits at offsets 1 through g-k-1."""
    y, dual = v, retiming_word(v)
    # Keep one cycle or just g observations, whichever is shorter.
    hits = [0]
    while True:
        hits.append(hits[-1]+y[-1])
        if len(hits)-1 == g:
            end = y
            break
        y = sweep(y)
        if y == v:
            end = v
            for _ in range((g-1) % (len(hits)-1)):
                end = sweep(end)
            break
    q, r = divmod(max(1, g-len(v)), len(hits)-1)
    return end == dual, q*hits[-1]+hits[r]-v[-1]


@dataclass
class Match:
    s: int
    r: int
    prefix: tuple
    tail: tuple
    small_hits: int
    large_bits: list

    @classmethod
    def read(cls, m, n, s, r):
        """Use elapsed times from the two packed roots, possibly out of phase."""
        if not 2 <= m < n or r < n-1:
            raise ValueError("use 2 <= m < n and r >= n-1")
        u, left = front(m, s, 2*s)
        y, right = front(n, r, 2*r-(n-m))
        if not u[-1] or y[:m] != u:
            raise ValueError("a balanced match at a smaller terminal visit is required")
        return cls(s, r, u, y[m:], sum(left), right)

    def transfer(self, shorter):
        """Use the shorter period and visit count. None excludes this return candidate."""
        if shorter.visits != 2*self.small_hits:
            return None
        g = shorter.period-2*self.s
        if g <= 0:
            raise ValueError("inconsistent shorter period")
        closed, hits = closed_tail(self.tail, g)
        if not closed:
            return None
        k = len(self.tail)
        period = 2*self.r-k+g
        if g > k:
            visits = 2*sum(self.large_bits)+hits
        else:
            visits = 2*sum(self.large_bits[:(period+1)//2])
            if not period % 2:
                visits += self.large_bits[period//2]
        return Totals(period, visits)

    def from_gap(self, g, endpoint):
        """Use the next smaller terminal hit length and row, with no supplied counts."""
        if g < 1 or len(endpoint) != len(self.prefix) or not endpoint[-1]:
            raise ValueError("invalid terminal hit")
        if contact_reflection_diagonal(self.prefix) != endpoint:
            return None
        return self.transfer(Totals(2*self.s+g, 2*self.small_hits))


def six(m):
    if m < 114 or m % 32 != 18:
        raise ValueError("use m = 114 + 32j")
    sample = Match.read(m, m+6, m+3617, m+3623)
    if (sample.tail, sample.small_hits, sum(sample.large_bits)) != ((5,1,0,0,0,0), 394, 349):
        raise AssertionError("unexpected six-particle match")
    return sample


def lookup(m, program, limit):
    sample = six(m)
    reply = subprocess.run([program, '--cap', str(limit)], check=True, capture_output=True,
                           input=' '.join(map(str, sample.prefix))+'\n', text=True)
    data = json.loads(reply.stdout)
    if data['status'] == 'cap':
        # The next hit has positive even offset from the current terminal visit.
        gap = max(1500, 2*(limit//2+1))
        return dict(gap_at_least=gap, shorter_at_least=2*sample.s+gap,
                    larger_at_least=2*sample.s+6+gap+(4-gap) % 14,
                    later_larger_at_least=2*(sample.s+gap)+6)
    if data['status'] != 'hit':
        raise ValueError("a terminal visit must recur")
    g = data['steps']
    endpoint = tuple(data['row'])
    out = {'gap': g}
    if contact_reflection_diagonal(sample.prefix) == endpoint:
        out['shorter'] = Totals(2*sample.s+g, 788).count(m)
    else:
        out['shorter_at_least'] = 2*(sample.s+g)
    larger = sample.from_gap(g, endpoint)
    if larger is not None:
        out['larger'] = larger.count(m+6)
    else:
        out['larger_at_least'] = 2*(sample.s+g)+6
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('m', type=int)
    parser.add_argument('event_clock')
    parser.add_argument('cap', type=int)
    args = parser.parse_args()
    print(lookup(args.m, args.event_clock, args.cap))
