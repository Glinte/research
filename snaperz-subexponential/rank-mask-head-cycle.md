# Closed cycles with one long sixteen-zero return

For every \(p=3q\ge468\), there is a Catalan cycle of width
\[
                  n=2q^2+6q-5+p-482
\]
with minimal period p and exactly one [sixteen-zero
visit](rank-mask-head.md) per period. Its excess is \(c=p-466\).
These are **nonpacked cycles**. In particular, even on a closed
physical suffix, the average excess can be of order \(\sqrt n\).

Thus no absolute K and state potential V can give
\[
         \sum_{a<j\le b} c_j \le K(b-a)+V(X_a)-V(X_b)
\]
on all inverse section trajectories. Just take one return, whose
two endpoints coincide. The same applies if only letters above a
fixed threshold contribute. A width-dependent additive allowance
independent of the number of periods also fails by repetition.
The [window bound](rank-mask-head-wedge.md) limits the mean
to \(O(n/\log n)\) on all cycles through this section.
A constant bound specifically for the packed lap remains open.

First build an auxiliary cycle with head ramp \(1,2,\ldots,p\).
Then replace the first two piles with eighteen piles, preserving the
input to the rest of the cycle.

## Building the ramp by gap walks

Here \(p=3q\ge9\) suffices. Use [gap walks](gap-walks.md) of
period \(2p\), in the order from lowest to highest. Each peak of the
current walk has one of three choices for the next walk.

* S shares the peak \((s,h)\), placing valleys at \((s\pm1,h-1)\).
* T places a valley at \((s,h)\).
* O places nothing.

Merge duplicate valleys. For successive valleys \((s,u),(s+d,v)\)
the intervening peak is at
\[
               (s+(d+v-u)/2,\ (u+v+d)/2).
\]
Call a peak fresh if it was not shared with the previous walk.
Always use S at fresh peaks. We check the other requirement for
lifting as well. If a walk returns to an S peak's height two ticks
away on either side, that point must itself be an S peak.

Write \(B_b(h)\) for a walk with b equal peaks at height h,
two ticks apart and centered about a specified origin, with no
other peaks. We reach
\[
    B_{3k}(h_k),\qquad h_k=(k+2)p-k^2-5,\qquad 2\le k\le q.
\]
The final block is a walk alternating between
\(N=2q^2+6q-5\) and \(N-1\).

### Start

The first walk is the triangle with its only peak at \((0,p)\)
and valley at \((p,0)\). Here is the full list through the first
block of six. In each row, use S on all fresh peaks. The last column
specifies the choice on all shared peaks when passing to the next
row. In row four, read the three letters in order around p.

| Walk | Fresh peaks | Shared peaks | Choice on shared peaks |
|---:|---|---|---|
| 1 | \((0,p)\) | empty | |
| 2 | \((p,2p-2)\) | \((0,p)\) | T |
| 3 | \((p\pm2,2p-2)\) | \((p,2p-2)\) | S |
| 4 | \((0,3p-6)\) | row 3 | OTO |
| 5 | \((\pm3,3p-5)\) | \((0,3p-6)\) | O |
| 6 | \((0,3p-4),(p,4p-10)\) | fresh pair of row 5 | O |
| 7 | \((p\pm3,4p-9)\) | fresh pair of row 6 | T |
| 8 | \((p\pm1,4p-9),(p\pm5,4p-9)\) | fresh pair of row 7 | S |

These follow by the two-valley formula. For example the gaps of
length six and \(2p-6\) between the two fresh peaks of row five
produce the two fresh peaks of row six. All S peaks have at least
two descending steps on each side except where joined to another S
two ticks away, as read from the listed peaks.

### Enlargement from \(3k\) to \(3k+3\)

Translate the current center to zero. Put \(b=3k,\ h=h_k\) and
\(H=h+p-b-1\). Use S on all b peaks. This keeps them and creates
one fresh high peak \((p,H)\). On the retained block use
\((\mathrm{OTO})^k\), while sharing that high peak.

After this step and the next \(k-1\) steps, the fresh peaks form
two groups as follows, with \(a=1,\ldots,k\). Spacing within
each group is six, and an empty group is omitted.

| Center | Count | Height |
|---:|---:|---:|
| p | \(a+1\) | \(H+a\) |
| 0 | \(k-a\) | \(h+2+a\) |

At each stage the remaining peaks are exactly the preceding fresh
ones. To pass to the next stage use O on those remaining peaks.

For \(a=1\), the T valleys are spaced by six and the two outer
ones are each at distance \(D=p-b+3\) from the high peak, lower
by \(D-4\). This gives the table by the two-valley formula.
For \(a<k\), successive fresh peaks of the same group create
a new midpoint peak one higher. Across the two gaps between
groups the distance is D and the height difference is \(D-6\).
Sharing both ends gives a new peak three ticks from the higher end,
one higher. This grows the high group and shrinks the low one.
The required S peaks have no unit descent followed by an ascent.
Within each group a retained midpoint, if present, is three ticks
away and one lower. Across a gap between groups, if a retained
peak intervenes, it is three ticks from the lower fresh peak and
one lower still. If none intervenes the height difference is
\(D-6\). At the end the sole remaining low peak is below both
outer high peaks. These checks cover all neighbors of fresh peaks.
In the initial lift of the block, adjacent S peaks share their
unit legs, and the new high peak stands above both its neighbors.

At \(a=k\) use T on all retained peaks. Between consecutive
fresh peaks, the T midpoint is one lower, filling in two more
peaks at the fresh height. The last retained low peak at zero
is \(p-b\) ticks from either outer high peak and lower by
\(p-b-2\). Its T fills in one more peak two ticks beyond each
end of the high group. The resulting block has \(3k+3\) peaks,
center p and height \(H+k=h_{k+1}\). This took \(k+2\) lifts.

## From walks to ordinary inverse ticks

The block of size \(3k\) has walk index \(i_k=k(k+3)/2+3\).
Copy the last alternating walk until there are N walks. All peaks
below N have been shared, the first valley is at zero and the walks
are ordered. Thus the [scattering test](gap-walks.md#an-exact-test-for-the-full-family)
applies. For the Catalan bounds, walk one has minimum zero and
walks two through eight have minimum at least \(p-1\). For
\(2\le k<q\), walks from \(i_k\) through \(i_{k+1}\) have minimum
at least
\[
     h_k-(p-3k+1)=(k+1)p-k^2+3k-6\ge i_{k+1}-1
\]
using \(p\ge3(k+1)\). In particular walk i has minimum at least
\(i-1\). For \(p\ge468\) these bounds give slack at least 30
for every \(2\le i\le i_q\).

Schedule vertex j of inverse tick t at walk time \(s=2t+p-j\).
Each walk i has a unique rising step arriving on that diagonal.
Indeed \(s+y_i(s)\) advances by two on a rise and zero on a fall.
The arrival height \(P_i(t)=j\) is nondecreasing in i since higher
walks reach the diagonal no later. Also \(P_i\ge i\) and
\(P_N=N\). These are therefore the prefix masses of a Catalan row.
They evolve by inverse sweeps. The number rising into j is its
incoming gap, and the number arriving from the right is the gap
already processed by vertex \(j+1\) one step earlier. The
scattering gate is precisely the [rank involution](facilitated-sweep.md#particle-gates-and-reordering)
in decreasing rank order, with the two exterior reflections.
Equivalently, on each edge the upper endpoint of tick t acts one
step before its lower endpoint, which acts one step before the
upper endpoint of tick \(t+1\).

The triangle gives \(x_0(t)=t\) for \(1\le t\le p\). By the
[inverse flux rule](local-history.md#1-enough-local-information),
\(x_1(0)=0\), and \(x_1(t)=p-1\) for \(1\le t<p\).
Indeed the head resets at zero and rises on every other tick,
so site one receives \(p-1\) and stays occupied until the next
reset. Its drop forces \(x_2(p-1)=0\), and \(x_2\) is positive
on all other ticks, including zero since its support persists
while site one is vacant.

## Inserting the sixteen-zero section

Take \(p\ge468\). Retain the old suffix from site two, moving it
to start at site eighteen. Replace the first two piles at old tick
16 by
\[
                 (p-450,0^{16},p-17).
\]
This adds \(p-482\) mass. Change the width by that amount, adjusting
only trailing zeros. The old support fits in the first \(i_q\) sites
and \(i_q+16<n\). The new prefix bounds follow from the first pile
through cut 17 and from the 30 units of slack thereafter, since
\(16-(p-482)\le30\).

Use offsets from this proposed visit. Set \(c=p-466\) and
\(A=p-16\), so offset A corresponds to old tick zero. Prescribe
site seventeen to be zero at old tick zero and at old ticks
\(1\le t<p\) to equal
\[
                         \min(p-1,p-33+t).
\]
This has the old site one's support, and on its only drop the same
pile \(p-1\). Its flux into the retained suffix is therefore exactly
the old flux.

To check the proposed prefix, use the [first sixteen sites'
template](rank-charge-head.md#two-marked-charges-per-visit)
with both excesses c. Site sixteen is born at offset 16 with c.
It gains one each tick through offset 450 inclusive, reaching
\(c+435=p-31\) at 451. It stays there until its drop at A
and is empty from \(A+1\) through the next offset 15.
These updates agree with the prescribed support of site seventeen.
In turn site seventeen drops at \(A-1\) when site eighteen is
vacant. It receives \(p-32\) at A, grows for the following 31
ticks while sixteen is absent and then stays at \(p-1\) until
its next drop. This verifies all the updates, so the proposed
row returns. The template gives exactly one visit per period,
proving minimality.

The [constructor](rank_mask_head_cycle.py) reads a row directly.
Each peak \((s,h)\) ends a stretch of rising steps at tick
\((s+h-p)/2\). If the next peak is w ticks away, the current
cut mass is \(h-w\). Constantly many arithmetic progressions
per walk suffice, giving linear work in the width in word
operations. The [tests](test_rank_mask_head_cycle.py) check
the scattering and ordinary clock through period 60 and run
the reference sweep for the full section cycles at 468 and 501.

## Where the construction leaves the packed lap

At every phase the support lies in the first \(i_q+16\) sites.
The last site never becomes one, so the
[erasure core](eroding-prefix-invariant.md) is n. In fact no
packed completion can even have the same first \(i_q+17\)
piles at a phase of this cycle. Under the forward sweep all
but the last output of that prefix are determined internally.
The intermediate last pile is zero, since with the original
zero tail there is never a particle outside the active region
and mass is conserved. The gate \((0,b)\mapsto(0,b)\) keeps
that zero for any continuation. Inductively it stays zero
forever, excluding the all-one phase of a packed lap.

At **even** packed widths just 21 entries suffice to exclude
the proposed visit. At old tick 16 the first five cut masses
from the table of peaks are
\[
               16,\quad p+15,\quad p+16,\quad 2p+13,\quad 2p+15 .
\]
Thus the new visit starts with
\((p-450,0^{16},p-17,1,p-3,2)\). The head followed by zero
excludes the aligned [pair sector](local-score-obstruction.md#1-a-cube-with-exactly-one-canonical-vertex).
The staggered sector requires an even head, and for even p
the pair at sites 19 and 20 is an odd pile followed by two,
which is forbidden. These restrictions concern this particular
construction. They leave the attainable packed excesses open.
