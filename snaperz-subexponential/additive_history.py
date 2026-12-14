"""First failure of A+B=C and a grammar of the matched triples."""

from typing import NamedTuple

from local_history import Predictor


class Match(NamedTuple):
    length: int
    triples: int
    rounds: int


def match(words, a, b, c):
    """Use three equal-length integer words in one local_history_words.Words table."""
    n = words.size[a]
    if words.size[b] != n or words.size[c] != n:
        raise ValueError("the three words must have equal length")

    history = Predictor(words)
    i = rounds = 0
    while i < n:
        rounds += 1
        copy = history.propose()
        if copy is not None:
            length = min(copy.length, n-i)
            for word in (a, b, c):
                length = words.common(word, copy.start, word, i, length)
            if length:
                history.copy(copy.start, length)
                i += length
            if i == n or length == copy.length:
                continue
        triple = tuple(words.at(word, i) for word in (a, b, c))
        if triple[0] + triple[1] != triple[2]:
            break
        history.put(triple)
        i += 1
    return Match(i, history.data, rounds)
