# A descent fixes a suffix of the row and its next splits

Write \(Y=P_i\) for the site of particle i on an ordinary packed
lap at width n, and \(Z_j=P_{i+j}\) for its j-th follower. An
absent follower has site \(+\infty\). Use one-based ranks and
zero-based sites.

Suppose Y makes a [straight valley](rank-periodic-valleys.md)
from g to h with \(g>h\). It moves left at each tick down to
\(\ell<h\), spends b visits there and then moves right at each
tick to h. End the valley at time zero and set \(d=g-h\).

**Reset.** At time zero
\[
             Z_j(0)=h+j \qquad(1\le j\le\min(d,b-1)).
\]
If \(d\ge b\), the next follower \(Z_b\) stays fixed above g
for as long as \(Y\le g-b\) from time zero onwards. The first
\(b-1\) followers throughout this interval are determined by Y
alone. In particular every [split](rank-follower.md) is known,
including the case \(b=1\) where every input splits. The low
interval may contain arbitrary peaks and changes of direction.

**Half-width bound.** If Y stays at h, consider the successive
bits \([Z_1(t)>h]\) starting at \(t=0\). Write \(O_w\) for w
consecutive singletons, and let \(H(O_w)\) be its
[erasure time](eroding-prefix-invariant.md). Use only as many
of the following bits as fit while Y is still at h.

* When \(b\le d\), the bits agree for the entire stay with the
  head-singleton word from \(O_b\).
* When \(b>d\ge2\), the first \(H(O_d)+1\) bits agree with the
  head-singleton word from \(O_d\). For \(b>d=1\) the first two
  bits are 10.

The smaller width satisfies \(2\min(b,d)\le n\). This trades
a large drop or a large bottom duration for a known history.
The prediction begins at a fixed phase of a packed orbit.
It is independent of the actual remaining suffix.

## Opening the staggered positions

The [valley formula](rank-periodic-valleys.md#the-stronger-statement)
gives \(Z_j(1-j)=h+1\) for \(1\le j<b\). At \(j=b\) it gives
\(Z_b(1-b)=r\ge g+1\), since the frozen height r exceeds g.
Form the diagonals \(D_j(u)=Z_j(1-j+u)\) for \(0\le u<j\).
To advance from u to \(u+1\), take j downwards from b to \(u+2\).
The old site and the updated left neighbor are \(D_j(u)\) and
\(D_{j-1}(u)\), and the old right neighbor is \(D_{j+1}(u+1)\).

At \(u=0\) the diagonal below b is flat at \(h+1\). Whenever
it is flat at \(h+1+u\) and \(u+2\le d\), the b-th follower
has gap at least two to this level and stays put. Each earlier
update has gap zero to the left and a separated right neighbor,
so all the updated sites below b rise to \(h+2+u\). This proves
the reset by induction. For \(d\ge b\) it also preserves r up to
time zero, including the last update of rank b.

While Y stays at most \(g-b\), the j-th follower for \(j<b\)
stays at most \(g-b+j\), since a right move ends just one beyond
the updated predecessor. The b-th follower therefore keeps a
gap of at least two. The preceding rank always sees an untied
right exterior and can be advanced just from the known strip.

## Why the small orbit appears

As long as Y is stationary the row from Y onward obeys the
ordinary [rank gates](rank-history.md#result) with Y as its fixed
head. Translate h to zero.

For \(b\le d\) the first b ranks form \(O_b\) with an untied
exterior, so their evolution is exactly its closed sweep. For
\(b>d\) the first d sites are singletons and the next site is
occupied. By [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling),
the nonempty eroding prefixes of \(O_d\) agree with the beginning
of both the actual row and the closed orbit of \(O_d\). This
argument permits any nonnegative tail because a terminal zero
of the updated prefix leaves it unchanged and a terminal one
can affect only the last site being discarded.

At time \(H(O_d)-1\) the eroding prefix is a single one. In
both evolutions with \(d\ge2\) the next rank is at site one.
Indeed it started there and a fixed predecessor at zero prevents
it from going higher. Thus at time \(H(O_d)\) it is pulled to
zero in both, proving the extra bit. For \(d=1<b\) the same
pull occurs immediately. Finally \(i\ge g+1\ge d+1\) by the
Catalan position bound and \(n-i\ge b-1\) by the valley formula.
Hence \(n\ge d+b\).

## The two ends of an inverse site interval

Use the [site transfer](rank-factor-transfer.md#the-exact-missing-information)
in inverse time. At a maximal 01 interval \([a,c)\) for sites
\(h-1,h\), let i be one plus the mass strictly before h at
time a. Write \(Q(t)=P_i(-t)\), taking ordinary times modulo
the period. The profile is \(1-s_{h+1}(t)\), equal to
\([Z_1(-t-1)>h]\) there.

* At the right end, read \(Q(c),Q(c+1),\ldots\). If it has
  the form \(h,h-1,\ldots,\ell^b,\ldots,g\), with straight legs
  and \(g>h\), use the half-width rule reading the profile
  backwards from \(c-1\).
* At the left end read \(Q(a),Q(a-1),\ldots\) in the same form
  and read the profile forwards from a. Indeed the reversed ranks
  \(\widetilde P_{i+j}(t)=P_{i+j}(-t-j)\) obey the same gates
  by [staggered reversal](rank-follower-chain.md#proof-of-the-rule-on-a-split-of-gap-one).
  The new first follower at t is the original one at \(-t-1\).

Both tests use the rank path. No inference from the preceding
site alone is required or claimed. If the two known portions
meet, they determine the entire profile.

For either orientation the predicted portions have small pooled
factor counts whenever the smaller packed head words do. If D
bounds their ratios through width \(\lfloor n/2\rfloor\), a
length-k factor in a single portion has \(O(nDk)\) possibilities
across the pool. For each width the word is periodic and allowing
wrap adds at most k factors. This bounds all profiles fully predicted
from one end. For profiles needing two partial predictions it leaves
factors that cross the join, since the total profile length can change
even at fixed smaller widths.

## Following a moving head

The [decoder](rank_follower_reset.py) can continue past a guaranteed
interval. Keep the known initial strip of followers and a lower bound
L on the first unknown position. Initially L is \(g+1\) if \(d\ge b\)
and g otherwise, by the reset and ordering.

Advance the known strip until an update needs the outside tie. If
the last known follower has old position x equal to its updated
predecessor, a move right is forced when \(L>x\). Otherwise drop
that follower from the strip and take L equal to x. If no rank was
dropped, let z be the new site of the last retained follower, or Y
itself if none remains. Keep L when \(L>z+1\), since the first
unknown rank is then frozen, and take z as the new lower bound
otherwise. These rules follow directly from the rank gate.
The first known follower gives the split, and even with an empty
strip a lower bound strictly above Y proves a split.

The table uses all maximal straight descents ending in a straight
valley and starts the decoder after just one step back up, requiring
\(d>0\). Protected counts starts with \(d\ge b\). Covered counts
distinct free stays whose input split the decoder gives. Omit the
fixed first rank, the terminal rank and even ranks at even width.
Longest counts consecutive known split bits from one start.

| n | Starts | Protected | Free stays | Covered | Longest |
|---:|---:|---:|---:|---:|---:|
| 16 | 184 | 55 | 955 | 94 | 43 |
| 21 | 2,253 | 1,393 | 6,499 | 376 | 432 |
| 26 | 3,500 | 982 | 20,466 | 1,282 | 43 |
| 27 | 8,603 | 5,042 | 26,520 | 3,129 | 517 |
| 31 | 179,307 | 110,712 | 649,896 | 99,162 | 8,942 |
| 34 | 6,333 | 1,983 | 56,811 | 7,650 | 4,283 |
| 35 | 344,814 | 216,007 | 1,346,448 | 211,382 | 13,118 |
| 36 | 33,424 | 8,980 | 229,747 | 19,127 | 982 |
| 42 | 185,050 | 51,709 | 1,283,476 | 229,654 | 181,317 |

These are literal scans. The [tests](rank_follower_reset_tests.py)
check the staggered updates, the lower bound, the initial strips
on packed laps through width 23 and both profile orientations
against site supports through width 25.

    python3 rank_follower_reset.py 16 21 26 27 31 34 35 36 42
    python3 -m unittest rank_follower_reset_tests
