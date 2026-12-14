"""One binary source observed on every unmarked collision edge of a native history."""

from itertools import product

HEIGHT = (
    ("000012344444440000000000", "000000122222220000000000"),
    ("010123333333330101234567", "010123111111112301012345"),
    ("001222222222220012345666", "001222121212122200123444"),
    ("011111111111110123455555", "011111111111111101233333"),
)
STEP = 24


def lifts(word):
    return "".join(str(int(b > a)) for a, b in zip(word, word[1:]+word[:1], strict=True))


MASK = tuple(tuple(map(lifts, pair)) for pair in HEIGHT)


def address(j, t):
    q, r = divmod(j, 4)
    d, k = divmod(t-14*q-r, STEP)
    return r, d, k


def letter(words, message, j, t):
    r, d, k = address(j, t)
    return int(words[r][message[d]][k])


def pile(message, j, t):
    return 1+letter(HEIGHT, message, j+1, t)-letter(HEIGHT, message, j, t)


def phases(size):
    if not 1 <= size <= STEP+1:
        raise ValueError("two codewords do not cover every starting phase")
    out = {}
    for r, pair in enumerate(MASK):
        for a, b in product(pair, repeat=2):
            for i in range(STEP):
                out.setdefault((a+b)[i:i+size], set()).add((r, i))
    return out


def certificate():
    checks = 0
    for bits in product(range(2), repeat=3):
        data = dict(zip((-1, 0, 1), bits, strict=True))
        for t in range(STEP):
            for j in range(4):
                x = pile(data, j-1, t)
                y = pile(data, j, t)
                assert 0 <= x <= 8 and 0 <= y <= 8
                if (j+t) % 2 == 0:
                    assert (x == 0 and y % 2 == 0) or (x % 2 == y % 2 == 1)
                flux = x*(y == 0)-(x > 0)
                assert letter(HEIGHT, data, j, t+1) == letter(HEIGHT, data, j, t)-flux
                assert letter(MASK, data, j, t) == bool(x and y)
                checks += 1
    assert all(a != b for a, b in MASK)
    assert max(map(len, phases(22).values())) > 1
    assert max(map(len, phases(23).values())) == 1
    return checks


if __name__ == "__main__":
    print("local tests", certificate())
    print("lengths 23 and 24", len(phases(23)), len(phases(24)))
    for r, (a, b) in enumerate(MASK):
        print(r, a, b)
