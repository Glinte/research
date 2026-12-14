# Renewing one rank at a time under a common head history

Let M count the [productive root types](rank-gap-leaves.md).
Read just the bit indicating that the first pile is a singleton,
on ordinary packed outputs 1 through p. Write H for the maximum
of one and the number of distinct length-k factors divided by k.
No window wraps.

**If H is subexponential and M is exponential along a subsequence,
then on that same packed lap there are exponentially many separated
prefix rows with exactly the same long head word.** Their prefixes
have the same width, are isolated on the entire observed interval
and are connected already on a shorter common interval. The time
scale grows exponentially in n. In particular these are alternatives
for *active* ranks, even when some of the ranks stay apart most of
the time.

There are two further consequences.

* At a fixed positive fraction of the central rank gaps one can
  prescribe independently whether each gap reaches a single common
  threshold. The threshold is bounded independently of n.
* Either a single rank has exponentially many different split
  profiles on the **same schedule of free stays**, with all the
  earlier observations fixed, or there are complete binary trees
  of such choices of arbitrarily large fixed depth. At each level
  the rank is the same at every node. The choices at a node may
  depend on the path there.

This gives a sufficient growth test involving just H, the maximum
one-rank multiplicity and the branching depth. None of the needed
growth bounds has been established on the packed inputs.

## Sets of separated alternatives

Use \(n\ge2,\ k\ge n+1\) and an integer \(0\le r<n\). Put
\[
 R=2k+2nkr,\qquad I_i=[-R-(n+1-i)k,R+(n+1-i)k]
                      \quad(1\le i\le n).
\]
Choose a width \(2\le b\le n\). Consider a set of centers s in
the packed outputs, each having all of \(s+I_1\) available.

1. Cut b stays free on \(s+I_1\) if present. All cuts below b
   meet on \(s+I_n\).
2. The head bits on \(s+I_1\) agree across the set.
3. On the isolated b-particle orbit the rows at the centers are
   separated by more than k ticks. That is, no row can be reached
   from another in at most k ordinary or inverse sweeps. Different
   orbits are allowed.

Let A be the largest size of any such set, taking at least one.
It is enough to use \(k=(n+1)2^j\) for \(0\le j\le 2n\).
Then
\[
            H\le M,\qquad A\le O(n^2)J_0,\qquad
            M\le\operatorname{poly}(n)H A.                 \tag{1}
\]
Here \(J_0\) counts [prefix endpoints](rank-prefix-reach.md)
and is polynomially equivalent to M. For the first bound, the
[retimed letters](rank-gap-leaves.md) have factor ratio equal
to their alphabet size, at most M, and give the head bit.
For the second, take the first coverage on \(s+I_n\). The row
there belongs to \(J_0\) and the central row is at distance
at most \(R+k\) from it. Partition these offsets into intervals
of length k and use separation. In particular the physical
intervals of radius \(\lfloor k/2\rfloor\) about the centers
are disjoint.

### Aligning the head without giving a time offset

The following argument also works with a shorter list of scales.
Suppose \(k_1,\ldots,k_L\) are integers at least \(n+1\), and
each possible witness duration d admits a listed k with
\(d\le 2k\) and \(k\le C d\). Then
\[
          M\le L(1+C)\operatorname{poly}(n)H
                      \max_{\text{listed }k} A(k),          \tag{2}
\]
where \(A(k)\) uses just k. The indicated dyadic list admits
\(C=n+1\). Alternatively fix a positive integer l and take
\(k_j=\max(n+1,2^{\lceil jn/l\rceil})\) for \(1\le j\le 2l\).
Then \(C=(n+1)2^{1+n/l}\) suffices since \(p<4^n\).
Consequently it is enough for subexponential M to bound H and
\(A(2^{\lceil\alpha n\rceil})\) subexponentially for each fixed
rational \(0<\alpha\le2\). Conversely (1) bounds all these
quantities if M is subexponential. If M has positive exponential
rate and H has zero rate, choose l large and pass to a subsequence
to obtain a **fixed** such exponent with exponentially large A.

To prove (2), take an endpoint at t with a witnessing duration d
and some last required contact at cut a. Fix an admissible scale k.
For any fixed a the possible ends t are separated by at least
\(k/C\), since there is no earlier a-contact within the witness.
Ends within \(O(n^2k)\) of the packed boundaries therefore cost
only \(O(n^2(1+C))\) per a and endpoint width. Elsewhere enlarge
the radius about t successively from \(2k\) by \(2nk\) at a
time. The first component can grow fewer than n times. For
some r as above its width b at radius R is unchanged at radius
\(R+2nk\). This b covers the desired endpoint width. Every shift
\(s=t+j,\ 0\le j<k\), satisfies condition 1 since \(s+I_n\)
covers the smaller interval and \(s+I_1\) fits in the larger.

Choose the shift to limit the number of head words. The greedy
[phrase partition](local-history.md#4-bounding-the-number-of-phrases)
has \(O(nH)\) phrases. The first occurrence of every nonempty
factor contains a phrase end, since all but the last symbol of
each phrase have an earlier copy. Take the first occurrence of
the head factor of radius \(R+2nk\) about t. If its center is u
and it contains a phrase end e, choose j with \(u+j-e\) a
multiple of k. The head word on \(s+I_1\) is now read from e
and one of \(O(n^2)\) multiples. Thus only \(O(n^3 H)\) head
words are needed per r and k, with no factor k.

For each resulting width, scale, radius and head word take a
maximal separated subset of centers. Every other central row
is within k sweeps of a representative. Hence the endpoint at
t is read on a representative's isolated cycle at an offset in
\([-2k,k]\), by restriction to the desired width. The history
includes the entire witness, so for each cut a such offsets are
separated by at least \(k/C\) on this same cycle. This costs
at most \(1+3C\) per representative and cut. Summing and
using \(M\le(n-1)J_0\) proves (2).

## Independent central gap tests

Suppose a set as above has at least \(2^{\epsilon n}\) centers.
Write \(z_i=P_{i+1}(s)-P_i(s)\) for its central gaps,
\(1\le i<b\). They sum to at most n and determine the row.
Fix a sufficiently large integer D depending only on \(\epsilon\).
The entries exceeding D can be specified by their ranks and
values. Their number is at most \(n/D\). Thus there are at most
\[
             \sum_{j\le n/D}\binom nj^2
                      \le 2^{O(n\log D/D)}
\]
possibilities, using positive compositions of total at most n.
Fix these entries, retaining at least \(2^{\epsilon n/2}\)
different rows.

The binary vectors \(([z_i\ge q])_{i<b,1\le q\le D}\) still
distinguish them. If the largest independently prescribable set
of coordinates has size d, there are at most
\(\sum_{j\le d}\binom{nD}j\) such vectors. Indeed splitting on
the last coordinate, the union of the two projections has
dimension at most d and their intersection at most \(d-1\).
Induction gives the sum. Thus \(d=\Omega_\epsilon(n)\).
Retain a most frequent q among the chosen coordinates.
This proves the claim. All choices retain the common head and
the inner coverage. The same proof works for pile thresholds
at a positive fraction of sites, separately.

## The exact extensions of a prefix history

For rank i write \(Y=P_i,\ S_i=[P_i<P_{i+1}]\). At rank one
the pair \((Y,S_1)\) on \(I_1\) is given. At each successive
rank \(2\le i<b\), first compute the position and blocked-stay
tag of rank i on \(I_i\) extended by n ticks to the right.
The pair at rank \(i-1\) on \(I_{i-1}\) suffices by the
[follower rule](rank-follower.md#a-long-wait-costs-just-a-constant-word).
There are at least \(n+1\) ticks of left padding. Its no-tie
exception is impossible since then the cut would be free
throughout \(I_n\).

On every transition \(u\to u+1\) in this extended interval
for which Y has a free stay, give one bit \(S_i(u)\). These
are exactly the transitions ending with cut \(i-1\) free.
Thus the positions of all requested bits are known before
taking any of them. On each free run the first particle of
the isolated right suffix is stationary and the supplied
bits are its pre-sweep head singleton tests. Call the ordered
list of these bits the profile at rank i.

Recover \(S_i\) on \(I_i\) by the
[tie test](rank-peak-bits.md#recovering-the-next-particle-from-a-tie-test).
A right move forces an input split and a blocked stay forces
a tie. A left move preserves tie status. There are fewer than
n consecutive left moves, so the extra right margin suffices.
At rank b apply just the follower rule to get its position.
The central row is now known. At even packed widths all even
ranks have empty profiles by the [sector rule](native-arch.md).

Build a tree of successive profiles at ranks \(2,\ldots,b-1\)
over one separated set. Each center gives a distinct leaf.
Write B for the largest number of children of any node, taking
at least one. This can only decrease if one fixes more observed
prefix history. At a node of rank i there is also a direct cap
\[
                       B_{\rm node}\le\binom{n+b-i}{b-i}.
\]
Indeed the unknown sorted positions to the right of i at the
start of the extended interval, together with the known Y path
and the free exterior of b, determine that entire suffix.

A schedule is a list of increasing ranks supporting a complete
binary tree of choices. At the first listed rank take two
different child profiles at one node. Below **each** child the
remaining schedule must be realizable. Unlisted steps can
follow arbitrary paths separately in different subtrees.
Include the empty schedule. If d is the maximum length then
\[
              \#\text{centers}\le
                    \sum_{j=0}^d \binom{b-2}{j}(B-1)^j .      \tag{3}
\]
In fact the sum need only run over realized schedules, each
with weight \((B-1)^{\text{length}}\). For the induction, take
the union of schedules below all children. If a schedule occurs
under two or more children, it also occurs prefixed by this
node's rank. The two weights together pay for up to B copies.
At a leaf the empty schedule pays one. This proves (3).

Thus if \(d\log(2B)+d\log(1+n/d)=o(n)\) uniformly, interpreting
zero depth as zero cost, A is subexponential. Conversely an
exponential set forces either exponential fanout or unbounded
common schedule depth on a subsequence. With bounded fanout
the required depth is linear. Exponential fanout requires
linearly many remaining ranks by the direct cap.

## Where a large fanout can hide

Let V bound the individual factor ratios of the packed
\((P_i,S_i)\) words. If V is subexponential, exponential
fanout requires **one long periodic run of a moving particle**
on which exponentially many different split words occur at
the same phase of that position. This requirement concerns
just one rank on one stretch of the original orbit.

Indeed take a node with B children. Each gives a different
\((Y,S_i)\) factor on the extended interval used for its
profile. Write L for their common length. Their Y projections
are identical and nonconstant. A constant Y here would have
to use only free stays or only blocked stays by unit speed.
The first possibility contradicts the inner contact requirement,
and n consecutive blocked stays are
[impossible](rank-peak-bits.md#the-three-outcomes).

Take the first occurrences of these factors in the complete
packed pair word. Each contains one of \(O(nV)\) phrase ends
as before. Group by that end and the half of the factor
containing it, using halves differing in size by at most one.
One group gives \(m\ge B/O(nV)\) different starts at distance
at most \(L/2\) from one another.

For \(m>1\) every positive difference of their starts is a
period of the common position factor. Its least period d is
at most \(L/(2(m-1))\). Each difference e is divisible by d,
since the first d symbols agree after translation by e and
\(e+d\le L\). A nonzero remainder would preserve the length-d
word by a nontrivial cyclic rotation and contradict minimality.
Thus the entire union of the overlapping occurrences is
d-periodic in Y. At one phase of this run there are m different
length-L split words. In particular a period of the form qd
for the splits on the union requires \(q\ge m\).

## Checks

The [decoder](rank_gap_renew.py) reconstructs the schedule of
free stays from earlier profiles and recovers the central row.
The [tests](rank_gap_renew_tests.py) check packed windows
through width 14, the schedule bound on every subfamily of a
binary tree with three levels and the following two examples.
Use \(k=n+1,\ r=0,\ b=n\), numbering the first output one.

| n | Centers | Common head length | Only branching rank | Fanout |
|---:|:---|---:|---:|---:|
| 25 | 886, 2760 | 1405 | 17 | 2 |
| 31 | 5524, 6929, 109584 | 2113 | 17 | 3 |

    python3 -m unittest rank_gap_renew_tests
