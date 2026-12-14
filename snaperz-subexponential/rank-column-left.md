# Independent phases through eleven neighboring columns

The [one-column example](rank-single-reflect-obstruction.md)
uses runs separated by one empty tick. This is restrictive.
The [delay theorem](rank-column-delay.md) rules out its long
ordinary stretches followed by an early discharge in a narrow
trajectory.

There is a different local obstruction using **thirteen empty
ticks** between runs. It extends six columns to the left and
four to the right. Every column satisfies the inverse dynamics,
the alternating parity rules and a cyclic discharge reflection.
Every incident cut has a normalized surplus profile between 0
and 45 attaining zero. The [finite check](rank-column-left-check.py)
verifies all possible joins of four pieces, sufficient for the
whole family below.

For every positive k there is such a strip with all these words
individually having concatenation grammars of size \(O(k)\).

* Each single collision mask and each surplus or increment word.
* Each episode word \((z,e,u)\) of the
  [even-width criterion](rank-single-even.md).
* Each complete pile history except the central one.

Yet **at the center** both the paired collision masks and the
extra episode word \((a,[e>0])\) have factor ratio
\(\Omega(2^k)\). Thus even several neighboring contact and
reflection tests leave the alignment problem open.

These are strips with open boundaries. They are **not full
trajectories**. In fact the particular leftmost column used here
fails the next extension, as shown below. This gives no lower
bound on counting packed orbits.

## The four pieces

Number sites relative to a central even site, from \(-6\) to 4.
Write x for a pile, S for its support and L,U for the supports
immediately to its left and right. Write D for the surplus at
the incoming cut, so that the outgoing surplus is \(D+x-1\).
Number ticks from zero, choosing site zero to be a right member
on odd ticks. This is just a choice of phase on a cyclic strip.

A piece has 94 ticks. Choose \(A\in\{5,9\}\) and \(I\in\{0,1\}\).
At site zero use four positive episodes, each preceded by 13
empty ticks. The table gives initial left absence a, final
left collision length b, initial pile h and the U bits v during
the a ticks. The last b right bits are always \(1^{b-1}0\).
On preceding empty ticks keep U equal to the first bit of v.

| Episode | a | b | h | v |
| --- | ---: | ---: | ---: | --- |
| Variable | A | \(13-A\) | \(13-A\) | \(1^A\), changing the middle bit to zero when I is set |
| First fixed | 5 | 2 | 10 | 11110 |
| Middle fixed | 5 | 2 | 2 | 01110 |
| Last fixed | 5 | 10 | 2 | 01111 |

L is positive on the first and last of each group of 13 empty
ticks, zero in between. Start D at 10. Subtract h at the
birth step and add one on each final left collision. The four
changes are \(0,-8,0,8\), giving the same height on exit.
The fixed episodes give the strip its contacts. For instance
the first discharge in the middle fixed episode resets x to
one and sends one to the next site. Both piles are then one
while D is zero, giving three consecutive cuts of height zero
at the same tick.

### Going left

Here is the rule used six times to supply the next pile y to
the left. Everything is cyclic within one piece. On the tick
preceding an x episode set \(y=h+1\). On the first empty tick
after an episode set y to one if there is another empty tick
after it. All other ticks with x zero have y zero.

During a positive x episode y is zero until L turns on.
It is then one if the following gap has more than one tick.
For a unit gap, the current episode has L on from the start
in each use of the rule. Write H for the next birth amount.
On the positive ticks numbered t from zero put
\(y=1+\min(H,t)\), so that the unit gap can supply H.
The incoming surplus at y is \(D+1-y\). On a positive y
tick its own left bit is \(1+yS-y'\), with \(y'\) the next y.
On a zero y tick set that bit precisely if the preceding or
following y is positive.

The finite check confirms these choices, including the unit-gap
condition. In particular the unfilled part of each long gap at
the center lets the left neighbor drop after its first tick and
return just in time for the birth.

### Going right

Site one's support is U from the center. For sites r from 1 to 4
use the indicated zeros of **their right neighbor's support**,
with all other bits one.

| r | Zero ticks |
| ---: | --- |
| 1 | 0, 24, 38, 42, 43, 44, 62, 63, 64, 92, 93 |
| 2 | 23, 37, 41, 59, 61, 62, 63, 64, 65, 91 |
| 3 | 22, 36, 40, 44, 58, 59, 60, 90, 91, 92 |
| 4 | 21, 35, 39, 43, 57, 63, 89 |

When I is set add one zero at \(13+\lfloor A/2\rfloor-r\)
in each row. This is the early discharge translated left in
time by one tick per site. The support at each new site has
zeros, so start at any such zero and run the inverse update
for one circuit to obtain its piles.

## Why the finite check suffices

The [checker](rank-column-left-check.py) uses only standard
Python and assertions. Run it with assertions enabled.

    python3 rank-column-left-check.py

It builds the four pieces separately and tests all sixteen
ordered joins, including each piece with itself. For every
tick the tests check the supports across each internal edge,
the common surplus and
\[
  x'=\begin{cases}
     1-L+xU&x>0,\\
     \max(0,y-1)&x=0
  \end{cases}
  \qquad
  D'-D=\begin{cases}L&x>0,\\-x'&x=0.\end{cases}
\]
Here y is the pile immediately to the left. At the open left
edge the incoming amount at an empty site is given by the
surplus decrease and a positive amount requires the prescribed
left bit. Only support is supplied across the open right edge.
The [alternating tests](support-alphabet.md#two-ticks-at-even-width)
include parity of the pile and of D. The maximum incoming
heights in site order and the final outgoing maximum are
\[
             16,15,14,13,12,11,10,21,32,43,44,45 .
\]
Each piece already attains zero at every cut. Every equation
involves at most one join, so arbitrary concatenations work.

For reflection, record at every discharge the following empty
length if it is a drop, the preceding empty length if fresh,
the gain count, preceding collision length and amount sent.
Use zero for inapplicable lengths. Reverse the list and swap
the first two and last two entries in each letter. This is
the [discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
with the lengths of empty stretches retained. At each site
there is one common prefix P of the four reflected lists such
that for each piece the reflected and original lists are
\(P T\) and \(T P\) respectively. The checker verifies this
with the following prefix lengths in site order.
\[
                     10,4,13,10,10,4,7,4,4,4,2 .
\]
It also checks list concatenation across every join. Each
piece has both positive and empty ticks in each column, so
the runs used in these records span at most two pieces. Thus
on any palindrome of pieces the whole cyclic list reflects by
rotating just one P.

## Size separation

Take coprime \(p=2^k+1,\ q=p+2\), and use \(N=pq\) pieces
indexed in order from \(-(N-1)/2\) through \((N-1)/2\).
Use \(A=5+4[p\mid i]\) and \(I=[q\mid i]\) in piece i.
This gives a palindrome.

All data strictly on the left depend only on A, including the
incoming surplus at zero and the left mask B there. The right
mask C and the outgoing surplus at zero, and all data further
right, use one fixed piece off I. On I they likewise use one
fixed piece except at index zero. These dependencies are checked
on the four pieces. At zero the variable episode has
\((z,e,u)=(13,I,1)\). The other three triples are fixed.
Thus all the asserted small words are periodic up to one
exceptional piece. Binary doubling and cutting at the ends cost
\(O(\log N)\) rules.

At the center each length-\(94q\) factor of \((B,C)\) starting
on a piece boundary recovers q consecutive \((A,I)\) letters,
by the final B length and the extra C zero of the first episode.
Likewise take length \(4q\) on the episode word
\((a,[e>0])\). The q letters determine both starting residues
modulo p and q. There are \(N-q+1\) different factors at those
starts alone, proving both claimed lower bounds.

## Where the left extension fails

In every piece site \(-6\) starts a positive episode on tick
43 with \(a=1,b=8,h=2\), followed by one empty tick and a birth
of eight. Its incoming surplus is zero at the first left
collision, tick 44. If another pile y were supplied there it
would be positive and at most one, since its incoming surplus
would be \(0+1-y\). Thus y is one. This is a right tick at
site \(-7\), so its odd pile requires a positive neighbor on
its own left. That neighbor persists throughout the remaining
overlap and y cannot gain at all. It cannot supply the next
birth of eight. Thus going farther left would require different
choices or a different construction.

In fact one must change data closer to the center too. The
[eleven-tick gap test](rank-column-even.md#forced-singleton-hits-in-an-eleven-tick-gap)
shows that keeping the data at site \(-1\) would force four
extra hits per piece at site \(-2\) in any full extension.
