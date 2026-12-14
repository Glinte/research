# A split survives a straight descent and ascent

Let Y be any rank in a legal [particle sweep](rank-history.md#result).
Suppose the positions of Y at times 1 through m are
\[
  h,h-1,\ldots,\ell+1,\ \ell^b,\ \ell+1,\ldots,h-1,h,
  \qquad d=h-\ell\ge1,\quad b\ge1,\quad m=2d+b .
\]
The superscript denotes b successive visits. There is no condition on
Y at time zero. If Z is the rank immediately after Y, then
\[
                         Z(0)=Z(m).
\]
This holds at either parity. It extends the
[two short oscillations](rank-peak-context.md#the-split-indicator-on-two-short-oscillations)
to arbitrary depths, bottom durations and concatenations.

Unequal legs give a different restriction. If the ascent ends at k
instead of h, then **the lower endpoint must split**. For \(h<k\)
one has \(Z(0)>h\), and for \(h>k\) one has \(Z(m)>k\), with m
adjusted to the actual length.

## Consequence for peak and alignment checks

Join successive peaks at the same height h whenever the path from the
last visit of the first to the first visit of the second has the displayed
form. The split bit on the last stay of the first equals that on the
first stay of the second, provided both peaks have a stay. Indeed their
input times are 0 and m in the formula.

When successive peaks have unequal heights and both legs of the
intervening valley are straight, the lower peak is necessarily
free if it has a stay. Indeed its adjacent stay splits, and a single
split rules out J on the whole peak by the
[stay rule](rank-peak-bits.md#the-three-outcomes).

On a chain of joined duration-two peaks at one height the split bit B
is therefore constant. If either end connects to a taller peak by a
straight descent and ascent, the entire chain has B equal to one.
If B is one all these peaks are free, and if B is zero no stay splits.
Hence no two peak stays on such a chain can bear opposite marks in the
[separation test](rank-separation.md), however many copies of a pattern
occur there. The intervening stays at the bottom are necessarily blocked.
This also gives one piece for the [peak partition bound](rank-peak-context.md#counting-changes-of-prediction)
on any subsequence of those peaks in an individual key. Longer peaks can
have different first and last bits, so the argument does not bound the
separation scale on arbitrary paths.

## The stronger statement

Take \(h,k>\ell\) and \(m=h+k-2\ell+b\), allowing either endpoint
to be higher. Write \(Z_j\) for the j-th follower of Y, starting at
\(Z_1=Z\). Use \(+\infty\) for an absent follower. The first \(b-1\)
followers exist. During times 1 through \(m-b\), the position of
\(Z_b\) is a constant \(r>\max(h,k)\). The endpoints obey
\[
 \begin{aligned}
 Z_j(0)&=h+[r>h+1],& Z_j(m+1-j)&=k+[r>k+1] &&(1\le j<b),\\
 Z_b(0)&=r-[r=h+1],& Z_b(m+1-b)&=r-[r=k+1].
 \end{aligned}
\]
In particular a split at the entry when \(b\ge2\) requires exactly
\(b-1\) followers at \(h+1\) at time zero.

## Proof

On a left move a tied follower moves left too, and a separated one
stays still. Thus the tie is preserved in both directions. On a
right move the old follower must lie strictly ahead. A follower can
advance only from the updated site of its predecessor. In particular
\(Z(0)\ge h\).

**One bottom visit.** When \(b=1\), \(r=Z(1)>h\), since a tie
would persist through all left moves and prevent the first right
move. This rules out \(Z(0)=h+1\), which would force \(Z(1)=h\).
From \(Z(0)=h\) it must move to \(h+1\). From \(h+2\) or higher
it initially stays. During the descent and ascent it stays at r
until Y reaches \(r-1\) on the way up. At that step Z drops to
\(r-1\), preventing any further advance of Y on this ascent. Thus
\(k\le r-1\), with the drop occurring exactly if \(k=r-1\).
The formulas also hold for an absent Z.

**At least two visits.** Put \(a=d+1,\ c=d+b\), the first and
last bottom times of Y. The stays there must be J. The preceding
left move ended with a tie to the updated predecessor of Y, and
one tick of motion cannot create a gap of two. Each J restores
the tie, so this applies to all stays in succession. Consequently
\(Z(a),\ldots,Z(c-1)\) are all \(\ell\). The left moves give
\(Z(t)=Y(t)\) for \(1\le t\le a\) by tie preservation.
The right moves force \(Z(t)=Y(t)+1\) at \(c\le t<m\), starting
one step after \(Z(c-1)=\ell\) and using unit speed. Hence
\[
            Z(0)=h+u,\qquad Z(m)=k+v,\qquad u,v\in\{0,1\}.
\]
Write \(T=Z_2\). At the first tick \(u=0\) requires \(T(0)=h\),
since Z then stays by J. At the last tick \(v=0\) holds exactly
when \(T(m-1)=k\).

The positions just obtained for Z at times 1 through \(m-1\)
give the same valley with bottom duration \(b-1\). By induction
\(T(0)=h\) exactly when \(r=h+1\), and \(T(m-1)=k\) exactly
when \(r=k+1\). Since \(u=1\) implies \(T(0)\ge Z(0)=h+1\),
we get \(u=[r>h+1]\) and \(v=[r>k+1]\). The induction gives
the desired constant interval for \(Z_b\) and all the remaining
endpoint identities since \((m-1)+1-(j-1)=m+1-j\).

## The only exception through period six

Use the [one-sided repetition test](rank-repeat.md) at either
width parity. Suppose the transition word S of Y on an interval
has period \(d\le6\). Trim d ticks at each end. If Y is constant,
its blocked-stay bit A is constant by unit speed of the preceding
particle. Otherwise **the split-stay bit B has period d on the
remainder**, with just one possible exception up to translation
in time and height,
\[
                d=6,\qquad Y=(h,h,h,h,h-1,h-1)^{\infty}
\]
restricted to the given interval. This exception is necessary
even on packed laps, by the [width-42 witness](rank-alignment-census.md).
The [six-follower language](rank-periodic-six.md) and
[true-head calculation](rank-periodic-left.md) give additional
constraints on that case at even widths.

It suffices to treat a pair of interior ticks d apart. They
have d extra ticks on either side. Read the cyclic pattern of
Y values, a closed walk since S repeats. Here are the details.

**Forced stays.** Only a peak can have a free stay. The
[hidden excursion](rank-fringes.md#what-one-rank-can-hide)
of the preceding rank X in such a peak lasts as many steps
as there are visits in the peak. All stays of X inside this
excursion must themselves be free, since Y is strictly higher.
A free stay requires a right move followed, after the stays,
by a left move. Consequently a peak of duration three or five
cannot be free. Indeed an excursion of that length has at
least one stay and at most four moving steps. After deleting
stays its strict interior below the starting height forces
the moving steps to be UD or UUDD, neither containing DU.
Here U means left and D right. On every forced J stay B is zero.

Write h for the maximum of Y. If the follower Z ever reaches
\(h+2\) it stays there in both time directions on this interval.
The only other possible updates end at most at \(h+1\).
In that case every stay splits. Hence take \(Z\le h+1\).

**One rise and one fall per cycle, counting whole legs.**
First suppose all steps in each leg are consecutive. With
a peak of duration two, the straight-valley identity gives
identical B on the sole high stay of successive cycles.
The only untreated possibility is a peak of duration four,
with depth one and either one or two bottom visits. Two
bottom visits give the stated exception.

For one bottom visit, take
\(Y(0),\ldots,Y(5)=h,h,h,h,h-1,h\).
The one-visit valley on each side gives \(Z(0)=Z(2)=h\).
Indeed each indicated endpoint is either h or at least
\(h+2\) by the stronger statement above. Also
\(Z(-1)=Z(3)=h+1\). A tie at either descent would persist
and prevent the immediate rise.

Only the middle stay can split. If \(Z(1)=h+1\), the next
follower T must satisfy \(T(0)>h\). Since Z just descended
from \(h+1\), this means \(T(0)\ge h+2\). Equality would
give \(T(1)=h+1\) and \(T(2)=h\), preventing the required
rise of Z at time 3. Thus T is absent or at least \(h+3\),
frozen throughout the interval. This forces the middle split
on every copy. The argument for the middle stay uses only
the preceding and following valleys, both within the margins.

**An interrupted leg.** With a potentially free peak there
must be at least one high stay. An extra stay strictly
between maximum and minimum then requires depth two, a
double peak and a single bottom visit to fit into six ticks.
Set \(Y(0)=Y(1)=h\). On the descent to the bottom, Z must
be separated at the final left move or the immediate rise
would fail.

* If the interruption occurs on descent, Y at times 2 through
  6 is \(h-1,h-1,h-2,h-1,h\). The stay at 3 is J, so
  \(Z(2)=h-1\). Separation at the last descent forces
  \(Z(3)=h\). Then \(Z(4)=h,\ Z(5)=h-1\), preventing
  the last rise.
* On ascent the values are \(h-1,h-2,h-1,h-1,h\).
  To avoid a tie through the two descents requires \(Z(1)>h\).
  Thus Z stays at \(h+1\) through time 4, contradicting
  the required tie for the stay at 5.

**Several peaks.** At most two pairs of moving steps fit if
there is any stay. Two peaks therefore require alternating
movement directions, both peaks at h. A peak that could be
free has duration two. At least one of its neighboring valleys
has just one bottom visit, since two double bottoms would
require at least seven ticks. The one-visit identity on that
side forces Z at the start of the double peak to be h or
at least \(h+2\). Only h remains, so B is zero. This
exhausts the patterns and proves the assertion.

## Checks

The [tests](rank_periodic_valleys_tests.py) check every such valley
on the packed laps through width 19. They also enumerate follower
histories for both leg lengths independently from 1 through 5 and
bottom durations 1 through 8. These strips start with at most b
followers in positions \(h,h+1,h+2,\max(h,k)+1,\max(h,k)+2\).
At follower b the outside tie can be chosen independently at every
tick. Both permitted pairs of split bits occur for each shape.

A separate check takes every nonconstant closed unit-step pattern
through length six starting on a stay. It compares two interior
copies of the stay using four followers with free outside tie.
It imposes J on nonpeak stays and on peaks of duration three
and five. The only pattern admitting distinct split bits in
this relaxed check is the displayed period-six exception.

    python3 -m unittest rank_periodic_valleys_tests
