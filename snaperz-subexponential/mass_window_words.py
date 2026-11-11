"""Enumerate nonnegative window words with bounded total mass."""


def bounded_mass_words(length, mass):
    """Yield exactly binomial(mass+length, length) tuples, lexicographically.

    The iterative counter never visits an over-mass tuple. Its delay and
    output-copy cost are O(length), with O(length) working coordinates.
    """
    if type(length) is not int or type(mass) is not int or min(length, mass) < 0:
        raise ValueError('nonnegative integer length and mass required')
    word, total = [0]*length, 0
    while True:
        yield tuple(word)
        for i in range(length-1, -1, -1):
            if total < mass:
                word[i] += 1
                total += 1
                break
            total -= word[i]
            word[i] = 0
        else:
            return
