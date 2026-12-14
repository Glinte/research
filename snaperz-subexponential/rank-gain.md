# Reading a site's missing support from collisions on its left

Use the inverse packed trajectory at times 0 through \(p-1\),
cyclically. Write \(S_j=[x_j>0]\), with exterior zeros, and put
\(M_j=S_{j-1}S_j\). The [two collision masks](rank-gap-odd.md)
at a site are consecutive M's.

**Theorem.** For every width it suffices to bound the factor
ratio of the following words, one per receiving site \(j>0\).
At each tick read
\[
       (B,C,F),\qquad A=M_{j-2},\quad B=M_{j-1},\quad C=M_j .
\]
Here F is zero except at starts h of C runs with at least
**seven preceding C zeros and six preceding B zeros**.
On such starts take \(F(h)=A(h-2)\).

In particular three consecutive collision masks suffice, even
at odd widths. The extra observation beyond the usual two masks
is one bit at the indicated starts only. It can equivalently be
the parity of one empty stretch on the preceding site, as
specified below. The new record uses a joint word with those
bits attached. A bound for the unmarked pairs alone at odd widths
remains open.

Let D maximize one and the number of different length-k factors
divided by k over these words and positive k, without wrapping.
Then the exact packed period, midpoint indicator and pulse count
take \(\operatorname{poly}(n,D)\) bit work from n alone. This
uses the existing [support counter](support-mirror.md) and its
[separate support and collision criterion](rank-gap-odd.md#when-the-support-word-is-already-available).
No list of starts, lengths or bits is needed in advance.

## Which part of the gap is occupied?

Fix a receiving site j. Call the supports on sites
\(j-3,j-2,j-1,j\) respectively \(V,U,L,S\).
Each S run ends with a nonempty C run. Indeed a positive pile
changes to \(1-L+xS_{j+1}\), so it empties only on C. Once
the left neighbor is present it persists as long as S is
positive, including the first subsequent empty tick. Every
receiving site is empty at the root and positive at the all-one
row.

For a C start h let R count the preceding C zeros. Their S
word is \(0^z1^a\), where z is the preceding empty length and
a the initial part of this S run with L zero. Thus \(z\ge1\)
and \(R=z+a\). Let d be the distance in ticks strictly between
the last B hit **in that gap** and h. Set d to zero if there
was no hit.

* If \(a>0\), the tick just before the S birth sends a positive
  amount from its left. The left pile disappears on that tick
  because L is zero at the birth. Consequently this is a B
  hit. It is the last one because L stays zero until h.
  Thus \(d=a\). The d ticks form a whole empty stretch at the
  left site.
* If \(R=1\) then \(a=0\) and the only tick in the gap cannot
  have B positive. Otherwise the left pile would disappear just
  before h.
* Suppose \(a=0,\ R>1\). Then \(z=R\). The first empty tick
  has left pile one because it stays empty a second tick.
  The preceding tick had both L and S positive, so producing
  that one requires U positive then. U persists to the first
  empty tick, giving B there. Also the left pile at \(h-1\)
  exceeds one to create S at h. It must itself have been born
  on the preceding update since \(S(h-2)=0\) would reset a
  positive left pile to at most one. Hence there is a last B
  hit before \(h-1\). It drops L, which then stays empty up
  to and including \(h-2\). Otherwise it would have to vanish
  again at a later B hit. Thus \(d-1\) is the whole empty
  stretch at the left site and is positive.

In the last case the birth of L needs \(U(h-2)=1\), and
\(U(h-1)=0\) since otherwise L would vanish just before h.
Therefore \(A(h-2)=1\). In contrast, if \(a=d\ge2\) then
\(L(h-2)=L(h-1)=0\) and the U pile at \(h-1\) must exceed
one to create L at h. Thus \(U(h-2)=0\) and \(A(h-2)=0\).

The [forbidden empty lengths](gap-transfer.md#restrictions-from-the-preceding-cell)
2 and 4 now give the complete decoder.

| d | a |
|---|---|
| 0, 2, 4 | 0 |
| 1, 3, 5 | d |
| at least 6 | \(d(1-A(h-2))\) |

For d at least 6 the empty length on the left after the last
B hit is \(d-F(h)\), so its parity together with the known
parity of d determines F. This also shows that eligibility can
be checked on B and C alone by the two short lookbacks in the
theorem. Indeed a gap with R greater than one always has a B hit.

## Factor bound

Scan backwards. C implies S. At each start h decide whether
to fill the preceding B zeros with S ones, stopping at the first
B hit. This decision needs the preceding six ticks only.
If the previous gap has just one tick, detect it by \(C(h-2)\).
In every longer gap the last B is either visible in those six
ticks, giving d exactly, or the long case applies. Once a B
hit is reached, the remaining C zeros have S zero. When the
decision is to leave the gap empty no filling is needed.

Hence a factor of length k of S is determined by the corresponding
factor of the marked word with six preceding ticks and a single
bit for a fill started beyond the right end. This gives at most
\(2D(k+6)+6\) factors including the initial exceptions.
Three consecutive M histories taken **jointly** also supply
the marked factors with a constant extension. All adjacent pairs
are available among the marked words, including the final pair
by appending an exterior zero. The head has constant support.
The all-width criterion quoted above finishes the proof.

## Threshold and checks

The boundary at six is attained on one packed lap. At width
29, site 24, take \(h=1839,2761\) respectively. Both gaps
have \(R=7,d=6\). From \(h-8\) through h the masks are

    B       110000001
    C       100000001
    M_25    000000000

The two values of a are 6 and 0, with \(A(h-2)=0,1\).
Thus even adding the immediate right collision history on that
window does not distinguish the cases. This local example
leaves open a decoder using longer contexts.

The [check](rank-gain-check.py) compares decoded supports with
literal trajectories on all Catalan cycles through width nine
and packed laps through width 29. For a general cycle lacking
any C hit the checker supplies the initial S bit, which is then
constant. The following counts sum over all receiving sites.

| Width | C starts | Eligible | F ones |
|---:|---:|---:|---:|
| 21 | 5122 | 378 | 199 |
| 25 | 11987 | 1071 | 500 |
| 29 | 38050 | 3431 | 1532 |

    python3 rank-gain-check.py
