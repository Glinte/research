"""First contact of a long all-one suffix with arbitrary incoming gate choices."""

from typing import NamedTuple

from snaperz import sweep


class Proof(NamedTuple):
    widths: tuple[int, ...]
    further_falls: dict[int, tuple[int, ...]]


def incoming(word):
    """All possible rows after one tick, including the cut gate on the left."""
    for head in {0, word[0], word[0]+1}:
        yield sweep((head,)+word[1:])


def falls(word, limit):
    """All possible numbers of further strict falls, clipped at limit."""
    if limit == 0:
        return {0}
    r = len(word)-1
    while not word[r]:
        r -= 1
    if r == 0:
        raise ValueError("the tracked pile has reached the edge of the window")
    answer = set()
    for new in incoming(word):
        if any(new[r:]):
            answer.add(0)
        else:
            answer.update(1+k for k in falls(new, limit-1))
    return answer


def _suffix(block, length):
    copies = (length+len(block)-1)//len(block)
    return (block*copies)[-length:]


def _check(word, required):
    """Reject unproved branches. Empty required means activation is compulsory."""
    choices = set()
    for new in incoming(word):
        if new[-1] == 0:
            if not required or new[-len(required):] != required:
                return None
        elif new[-1] == 1:
            # The terminal singleton is pulled into the last site of the window.
            after = new[:-1]+(2, 0)
            choices.update(falls(after[-40:], 8))
            if 8 in choices:
                return None
        # A larger incoming pile is a push and violates the terminal bound.
    return choices


def certify():
    """Construct and check the nested suffix requirements through time 436."""
    phases = [(1,)*16]
    for _ in range(435):
        phases.append(sweep(phases[-1]))
        if phases[-1][-1]:
            raise AssertionError("early isolated contact")
    required = ()
    widths = []
    events = {}
    for t in range(435, -1, -1):
        # This search only has to exhibit one sufficient window at each time.
        for n in range(max(15, len(required)), len(required)+65):
            word = _suffix(phases[t], n)
            options = _check(word, required)
            if options is not None:
                if options:
                    events[t+1] = tuple(sorted(options))
                widths.append(n)
                required = word
                break
        else:
            raise AssertionError(f"no certificate for tick {t+1}")
    return Proof(tuple(reversed(widths)), dict(sorted(events.items())))


if __name__ == "__main__":
    proof = certify()
    print("Sufficient initial length", proof.widths[0])
    print("First pull and possible further falls")
    for tick, counts in proof.further_falls.items():
        print(tick, counts)
