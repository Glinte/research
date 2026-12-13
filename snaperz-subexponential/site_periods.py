"""Find the joint Snaperz period from two repeats at each individual site."""

from math import lcm
from typing import NamedTuple

from local_history import History, Local, extend, inverse, messages


class Periods(NamedTuple):
    period: int
    sites: tuple
    terminal_visits: int


def checked(row):
    x = tuple(row)
    mass = 0
    for i, a in enumerate(x):
        if type(a) is not int or a < 0:
            raise ValueError("nonnegative pile sizes required")
        mass += a
        if mass <= i:
            raise ValueError("negative prefix surplus")
    if not x or mass != len(x):
        raise ValueError("positive width equal to total mass required")
    return x


def shortest(word):
    """Least shift agreeing throughout the overlap of a nonempty word."""
    border = [0]*len(word)
    for i in range(1, len(word)):
        k = border[i-1]
        while k and word[i] != word[k]:
            k = border[k-1]
        border[i] = k + (word[i] == word[k])
    return len(word)-border[-1]


def result(sites, visits):
    p = lcm(*sites)
    return Periods(p, tuple(sites), visits*(p//sites[-1]))


def periods(row):
    """Use literal columns for at most four times the largest site period."""
    x = checked(row)
    columns = [[] for _ in x]
    bound = 1
    while True:
        while len(columns[0]) < 2*bound+1:
            x = inverse(x)
            for column, letter in zip(columns, messages(x)):
                column.append(letter)
        sites = [shortest(column) for column in columns]
        if max(sites) <= bound:
            visits = sum(c//2 for c in columns[-1][:sites[-1]])
            return result(sites, visits)
        bound *= 2


def short_shift(w, word, bound):
    """Least period <= bound of a compressed word of length 2*bound+1."""
    n = 2*bound+1
    prefix = w.slice(word, 0, bound+1)
    hits = w.near(prefix, word, 1, bound)
    if hits is None:
        return None
    d = hits.first
    if w.equal(w.slice(word, 0, n-d), w.slice(word, d, n)):
        return d
    return None


def ones(w, word):
    """Count active terminal flags by evaluating the grammar."""
    counts = [0]
    for j in range(1, word+1):
        if w.children[j]:
            a, b = w.children[j]
            counts.append(counts[a]+counts[b])
        else:
            counts.append(w.value[j] & 1)
    return counts[word]


def compressed(row):
    """Discover the same periods with independently copied site histories."""
    x = checked(row)
    table = Local()
    w = table.words
    table.histories = [History(w) for _ in x]
    hs = dict(enumerate(table.histories))
    bound = 1
    while True:
        duration = 2*bound+1-w.size[hs[0].data]
        x = extend(x, table, hs, table.work, duration)
        sites = [short_shift(w, h.data, bound) for h in table.histories]
        if all(sites):
            visits = ones(w, w.slice(table.histories[-1].own, 0, sites[-1]))
            return result(sites, visits)
        bound *= 2
