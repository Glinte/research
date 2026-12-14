# A constant support record requiring a cut every three records

The four [repetition decoders](support-repeat.md) can require
linearly many pieces even for a single repeated letter. Use the
same definitions on the first inverse lap from a Catalan input.
At site 12, counting from zero, the following aligned native word
has letter \((z,m)=(1,5)\) throughout. Append sixteen zeros.

    1 3 0 0 3 5 0 2 0 6 1 3 0 0 3 3 1 1 0 4

Append any Catalan suffix of primitive period q. The new lap has
period \(p=\operatorname{lcm}(36,q)\). On this one site the exact
minimum number of pieces after the prescribed trim is **p/18**.

## Certificate

The [finite check](support_constant_tests.py) verifies the initial
Catalan inequalities, native sector membership, primitive period 36,
maximum occupancy ten and a permanently empty last cell of the
36-site word. At the join, the ordinary sweep therefore sees
a zero on the left after sweeping the prefix. This gives independent
evolution and proves the period formula in both time directions.

The inverse lap starts at a zero of site 12. Its records, including
the one ending on the return to the initial row, read
\((A B C A D C)^{p/36}\), with the following marks.

| Record | \(b\) | \(\chi\) | \(u\) | \(w\) | U at the five positive ticks |
|---|---:|---:|---:|---:|---|
| A | 2 | 1 | 0 | 1 | 01110 |
| B | 4 | 0 | 1 | 1 | 11110 |
| C | 2 | 1 | 1 | 0 | 11010 |
| D | 2 | 0 | 1 | 1 | 11110 |

A consecutive piece is valid exactly when it omits B or omits D.
Without B, b is constant. Without D, b determines \(\chi\).
A piece containing both B and D includes A and C between two
successive occurrences of B and D in one order or the other.
A and D contradict the first and third decoder rows, B and D
the second, C and D the fourth.

Thus at most one position marked B or D can lie in each piece.
The trim deletes the first A and last C, leaving p/18 such positions.
Cutting immediately before every one except the first attains the
bound.

## Scope

* With [silent products](local-history-products.md) of width
  \(n-36\) as suffixes, the piece count is \(2^{\Theta(n)}\)
  at every sufficiently large width. Each separate adjacent support
  pair has period \(O(n\log^2 n)\), since it lies in a single
  block or crosses a permanently empty end cell. The same upper
  bound holds for the pair factor ratio.
* With [aligned dividers and padding](rank-alignment-orbits.md#choosing-the-suffix)
  the piece count is \(\Omega(n^{23/5})\) at every sufficiently
  large even width, within the native sectors.

The silent join excludes erodibility and hence the packed orbit.
Moreover, the extension allowing two phases per letter works here
with a single piece. B and D have opposite record parities, so
\((\chi,u,w)\) determines b given parity. The example leaves open
both the packed bound and the use of a bounded phase multiplier.

    python3 -m unittest support_constant_tests
