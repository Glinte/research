# Moving singletons separate marked masks from pairs

At even width the [marked collision criterion](rank-positive.md)
bounds the work in terms of individual masks. It can be
exponentially smaller than the [adjacent pair criterion](rank-local-pairs.md)
on open strips obeying even the packed rank reflection.

For every positive k there is a cyclic strip with eleven sites,
numbered from \(-6\) to 4, with the following properties.

* Every incident collision mask, even with both endpoint marks
  stored on the same edge, has a concatenation grammar of size
  \(O(k)\). At an exterior edge count only the mark of the site
  in the strip. Each cut surplus also has such a grammar.
* At site zero the pair \((A,C)\) of unmarked incident masks
  has factor ratio \(\Omega(2^k)\).
* The inverse updates and even-width parity rules hold, and
  all twelve cut surpluses lie in \([0,11]\) and attain zero.
  All twelve cuts obey the rank reflection with one common
  choice of time origin. The reflected discharge lists match
  at every site.

The left edge prevents the construction from extending to a
packed lap. This separates the criteria under local constraints.
Their asymptotic relationship on packed laps remains open.

## A movement that C cannot see

Use the notation of the [positive episode decoder](rank-positive.md).
At a site write L, S and U for the left, own and right support.
An episode of S has a ticks with L absent and b final ticks
with L present. Its initial pile is h. Write \(A=LS,C=SU\).
For \(a>0\) mark the first A hit on C, and also mark it on
A when the first U bit of the episode is one. A finite scan
of preceding run parity gives the sparser A marks from these.

A piece lasts 256 ticks. Its type is two independent bits
\(m,c\). At site zero make four episodes in the order shown,
each preceded by the stated number of empty ticks. Set
\(z=33+2m\).

| Empty length | a | \(b=h\) |
|---:|---:|---:|
| 33 | 57 | 2 |
| z | 0 | 1 |
| \(103-2z\) | 0 | 1 |
| z | 57 | 2 |

On the initial 57 ticks of each selected episode, the word
of U begins and ends with zero, with single zeros separating
runs of ones of lengths
\[
           3,1,i,1,3,1,j,1,3,1,i,1,3 ,
   \qquad (i,j)=
   \begin{cases}
       (7,11)&c=0,\\
       (9,7)&c=1 .
   \end{cases}
\]
On the final b ticks use \(1^{b-1}0\). At all empty ticks
take U zero and L one exactly at the two ends of each empty
stretch.

The last zero before the first A hit resets the pile to
one. It stays one until the drop, which sends nothing. Each
intervening singleton also sends nothing. Thus changing m
moves the singleton A hits with **no effect on C**. The two
selected episodes stay fixed. Changing c changes the interior
of C there with **no effect on A**. The C marks are fixed
and there are no A marks from site zero.

On the empty ticks set the incoming surplus to two. At
birth reduce it by h, then add one at each of the b hits.
Inside the episode the pile evolves by \(x'=1-L+xU\).
The incoming surplus can therefore depend only on m, and
the outgoing surplus, given by incoming plus \(x-1\),
only on c. On a moving singleton the pile is one and the
incoming surplus is one, giving the same outgoing value
as at an empty tick.

## The surrounding columns

The [checker](rank-positive-strip.py) constructs all four
types. Here are the rules for reproducing its columns. Use
cyclic coordinates within a piece, then concatenate. For
site r write \(D_r\) for the incoming surplus. In particular
\(D_{r+1}=D_r+x_r-1\).

**Six steps left.** Given a column x, put \(y=h+1\) just
before every birth of x of size h. If the empty stretch
following an episode has at least two ticks, put y equal
to one on its first tick. Elsewhere with x zero set y to
zero. During each episode let H be the birth size after the
episode if separated by just one empty tick, zero otherwise.
Number the ticks of the episode from zero. On tick t put
\[
                    y=L(1+\min(H,t)).
\]
The right support for y is S. Its own left bit is
\(1+yS-y'\) when positive. At a zero use one if either
adjacent y in time is positive, zero otherwise.
The new incoming surplus is \(D_r+1-y\).

**Four steps right.** The next support is U, with left
support S. Set the birth pile to the preceding x minus one.
On the a initial ticks of the new episode use the first
a bits of \((011101)^\infty\) for its right support. The
only a values needed are 0, 1, 5, 35 and 107. On the last b
ticks again use \(1^{b-1}0\). Extend the right bit backwards
across empty stretches from the next birth. Iterate the
positive pile update within each episode.

### What the finite checks prove

The checker tests all sixteen ordered joins, including
the internal seams of repeated pieces. It compares all
neighboring fields and checks the updates
\[
 x'=
 \begin{cases}
  1-L+xU&x>0,\\
  \max(0,y-1)&x=0
 \end{cases}
 \qquad
 D'_r-D_r=
 \begin{cases}
  L&x>0,\\
  -x'&x=0 .
 \end{cases}
\]
At the open left edge only the left support is specified,
with incoming amount at an empty site given by the surplus
decrease. A positive incoming amount requires left support.
At the open right edge only the right support is specified.

Take \(r+t\) odd as a right tick in the local piece clock.
On these ticks \(x\equiv L\) and \(D_r\equiv r+L\) modulo
two. On the remaining ticks \(D_r\equiv r\) and any positive
x is odd with U present. These are the
[alternating rules](support-alphabet.md#two-ticks-at-even-width)
with the origin shifted by one parity. In cut order from
\(-6\) through 5 the maximum surpluses over the four pieces
are
\[
             8,7,6,5,4,3,2,11,10,9,8,7 .
\]
Each piece already attains zero at every cut.

### Reflection on palindromes of pieces

Take any palindrome of piece types. In the following test
use the local tick \(0\le t<256\) of a piece. Its mirror
piece has the same type. At each cut r and \(1\le d\le11\)
the checker verifies
\[
  D_r(t)\ge d
   \quad\Longleftrightarrow\quad
  D_r^{\rm mirror}(256+30-t+r+d)\ge d .
\]
The right side starts indexing at tick zero of the mirror
piece and may run into its successor. All choices of this
successor are tested. Other d satisfy the equivalence
immediately by the bounds on the surplus.

For the packed coordinates take even central index J and
\(n-J=32\), and set time zero 31 ticks into the first
piece. At global tick T and cut \(J+r\) the rank
\(m=J+r+d\) belongs to its prefix exactly when
\(D_r\ge d\). The tested tick in these coordinates is
\(m-n-T\) modulo the whole word length. Thus the equivalence
is the [packed rank reflection](support-mirror.md#what-one-edge-sees)
on every cut of the strip. The checker verifies the reflected
support emissions too, including the exterior bits.

For a separate check on the discharge lists, retain the
empty lengths before and after the episode at fresh and
drop discharges respectively, using zero elsewhere.
Retain also the gain count, preceding C run length and
amount sent. Reverse the list and swap the two empty lengths
and the last two fields within each entry. At each site
all four piece lists have a common prefix F such that
a list \(F B\) reflects to \(B F\). The prefix lengths
in site order are
\[
                  2,2,2,2,2,2,0,0,11,12,12 .
\]
The checker also tests that these lists concatenate across
all joins. The inspected intervals for a discharge or an
episode mark have length at most 256, including their end
tests, so they fit within two pieces. Hence reflection
of the full list gives a single cyclic rotation.

## The separation

Take \(p=2^k+1,\ q=p+2,\ N=pq\). Index the pieces from
\(-(N-1)/2\) through \((N-1)/2\) and take
\[
                     m=[p\mid i],\qquad c=[q\mid i]
\]
on piece i. This is a palindrome. Each marked edge and
each surplus depends only on m on cuts through zero and
only on c on the remaining cuts. This is checked separately
for each marking and across all joins. The two marks on
an edge have opposite tick parity. Each whole word is
therefore a repetition of one exceptional piece and a
run of identical ordinary pieces, up to rotation. Binary
doubling gives \(O(\log N)=O(k)\) grammar rules.

The four unmarked central pairs on one piece are different.
Every length-\(256q\) factor starting on a piece boundary
therefore recovers q consecutive pairs of divisibility bits.
These determine the starting residues modulo both p and q.
The periods are coprime, so all \(N-q+1\) such nonwrapping
starts give different factors. Division by \(256q\) proves
the lower bound. The checker counts these factors directly
for \(1\le k\le5\).

    python3 rank-positive-strip.py

## Why the open boundary matters

In all four pieces site \(-6\) has piles \(8,1,1,0,2\)
at ticks 27 through 31 and requires positive left support
at tick 28, when its incoming surplus is zero. A further
predecessor y would have to be one there by nonnegativity
of its own surplus. This is a right tick of y, so its odd
pile forces its own left neighbor to be present. That
neighbor persists during the overlap. Thus y stays one
through tick 30 and cannot send the two required for tick
31. Extending left would require different columns.
