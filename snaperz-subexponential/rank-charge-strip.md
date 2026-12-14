# Two independent charge patterns can reach the same seven masks

The [seven-cut theorem](rank-clock-charges.md) recovers a prefix mass
word from a **joint** charge word and the initial state. Can one bound
its factor ratio using just the seven individual charge ratios? This
fails even when the entire suffix to the right follows the true inverse
rule, with a single open boundary on the left.

For each positive m take \(n=16+2m\) and \(l=n-13\). There is a cyclic
sequence of width-n Catalan rows in the alternating sectors, with exact
inverse updates at **all** sites \(l,\ldots,n-1\). On cuts \(l,\ldots,n\)
it satisfies [particle reflection](rank-clock-waves.md#one-comparison),
and each cut attains both zero surplus and prefix mass n. Write g for
the maximum number of distinct nonwrapping k-factors divided by k over
positive k, with minimum one. All the following hold also for cyclic
scores.

* Each individual charge word on the suffix has \(g=O(1)\). Even the
  joint word of **all but the first** has \(g=O(1)\).
* For every \(l\le j\le l+6\), the collision mask \(M_j\) and the prefix
  mass \(P_j\) have \(g\ge 2^m/136\).
* Of the unordered pairs of distinct suffix sites, just
  \(\{l,l+1\}\) and \(\{l,l+2\}\) have large joint score. Even a sum
  with any two fixed nonzero coefficients on either pair has
  \(g\ge 2^m/136\), in particular the
  [scalar pair reading](rank-charge-pairs.md). All other pairs have
  \(g=O(1)\).

The sequence has length \(\exp(O(n))\). On every joint reading above
the number of cyclic k-factors is \(O(k^2)\), so lengths \(O(n)\) show
only polynomial complexity. The separation occurs at exponential
lengths. The initial suffix is the same at every piece boundary,
including its adjusted counts. There are repeated rows and the left
prefix is externally chosen. This gives no obstruction to the
[typical pair criterion](rank-charge-pairs.md) on full packed laps,
where alternative strips can start farther left. It shows why the
[one-strip bound](rank-charge-bands.md#a-strip-costs-eight-charge-words)
cannot in general be reduced to individual scores by local consistency.

## A finite substitution

Use local cuts \(j=1,\ldots,14\), corresponding to \(l+j-1\). Write
\(p_j=P_{l+j-1}-(n-14)\), so \(p_{14}=14\). A piece starts and ends
with the suffix empty. Its complete specification is a hexadecimal
string for \(p_1\) on the rows before the 136 transitions. The next
value after the last is 14. For bits a and b concatenate

\[
         H,\quad (XY\text{ if }a=0,\ YX\text{ if }a=1),
         \quad Z_b,\quad T .
\]

    H   e78789a9a34443456122
    X   2123456781
    Y   21234567878781
    Z0  2123456785666666666661234566656781222222
    Z1  2123456785666123456666666666656781222222
    T   222221234441222123444444412221234122222123456789abcd

To recover the 13 piles, start from zeros, take an inverse sweep
on them in isolation, then add \(p_1(t)-p_1(t+1)\) to the first
pile. Prefix sums starting at \(p_1\) give the remaining cuts.
H reaches the common suffix \((0,6,0,4,0,2,0,\ldots,0)\).
X and Y are the [six-cut instructions](rank-clock-quiet.md#why-six-cuts-are-different-with-an-external-input)
with one extra receiving site on the left. Their order changes
charges only there.

The second choice uses a different mechanism. The two Z words
move a transfer of five to the first site between two positions.
It is followed in either case by five collisions, so moving this
transfer does not change the first charge word. The next two
sites do change theirs. One way to find the substitution is to
enumerate paths between equal suffix states with the first site
empty at both ends, discarding any path on which a completed
run there has unequal birth and collision counts. Look for two
paths of equal length with different seventh masks. The certificate
needs only the strings above.

For each piece also use a partner of the same length B = 136.
Its first input is
\[
           p_1^*(t)=\sum_{h=1}^{14}
                 [p_1(h-14-t\bmod B)\ge h].
\]
Replay the same way. On **each orientation separately** the
charge at local site 1 depends only on a, the charges at 2 and
3 only on b, and every other charge word is fixed. Here are
some exact readings from the original orientation, with offsets
from zero and indices local to the piece.

\[
\begin{array}{c|rrr}
t & u_1 & u_2 & u_3\\\hline
28 &-6(1-a)&0&0\\
60 &0&0&-4(1-b)\\
61 &0&-2b&0
\end{array}
\qquad
\begin{array}{c|rr}
t & M_7 & p_7\\\hline
37 &1-a&13+a\\
65 & b&14-b
\end{array}
\]

In fact for each of the first seven masks all four original
pieces give different words. The same holds for each corresponding
prefix mass word since its mask is the indicator of an increment
by one, and the next piece's first mass is fixed.

## Finite checks and joins

The [certificate](test_rank_charge_strip.py) checks these claims
on eight pieces. For each adjacent pair of cut words the
difference gives the physical pile. Reading backwards from the
empty end gives the remaining collision count y on each positive
run, reset to zero on empty rows. The charge is the first
difference of \(p_j+y\). Emptiness at the start of every piece
makes this calculation independent of all neighboring pieces.

To witness the left flux \(f=p_1(t)-p_1(t+1)\), put \(d=f+1\)
if \(f>0\). Otherwise put d equal to one if either f or the
preceding flux is negative, zero elsewhere. That preceding flux
at the join is always \(-1\). At width 16 use the three piles
\[
            (p_1+2-d-e,\ e,\ d)
\]
to the left of the suffix, with \(e=1\) on odd ticks and
\(e=d\bmod 2\) otherwise. The checks apply a full inverse sweep
and compare its entire suffix with the next row. They also
check all Catalan inequalities and the alternating pair constraints.
For width n prepend \(2m\) ones on odd ticks and
\((2m,0,\ldots,0)\) of length \(2m\) on even ticks. The old
head on even ticks was even, so the new pair across the join
is allowed. The prepended piles do not affect the updates on
the suffix.

At every local cut j the partner satisfies
\[
             [p_j(t)\ge h]=[p_j^*(h-14-t\bmod B)\ge h]
\]
for both orientations and every threshold \(1\le h\le14\).
In a cycle of pieces put the partner of piece i at index
\(-1-i\). If \(-B\le h-14-t<0\), the global comparison falls
in that partner. Otherwise the certificate checks the same
entry on every possible neighboring piece. Adding \(n-14\)
to both masses and thresholds preserves the reflection delay,
and lower thresholds are always met. Thus the comparison is
valid on the whole suffix.

## Joint factors at every length

Set \(p=2^m,\ q=p+1,\ N=pq+q\). In the first N pieces put
\[
                  a_i=[p\mid i],\qquad b_i=[q\mid i],
                     \qquad 0\le i<N.
\]
Use the partners in reverse order for the next N. Within either
half, any reading depending just on one bit in each piece has
one exceptional piece every d pieces for \(d=p\) or q. When
\(k\ge dB\) this gives at most \(dB\le k\) factors. Otherwise
starts missing all exceptions give at most B words, and starts
hitting an exception occupy at most \(k+B\) residue classes
modulo \(dB\). The two joins cost at most \(2k\) starts even
cyclically. This gives the asserted constant ratios. Taking
the product of the two single-bit factor bounds gives the
quadratic upper bound for any joint reading.

Take \(k=qB\) and the \(pq\) starts at offsets iB for
\(0\le i<pq\). Each factor lies in the first half. On any
reading revealing both bits per piece, the positions of ones
determine i modulo p and modulo q. The periods are coprime,
so all these factors are distinct. Their ratio is at least
\(pq/(qB)=2^m/136\), including on the indicated scalar pairs
by the isolated readings in the table.

    python3 -m unittest test_rank_charge_strip
