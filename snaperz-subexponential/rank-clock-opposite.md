# Two collision masks facing opposite directions

At **even width** the masks needed for one site can be taken
from opposite directions of time. The key is one tick that is
guaranteed to lie inside the reflected occupied run, even though
we do not know either endpoint of that run in advance.

Read inverse time from the packed root through the tick before
its return. Write
\[
 S_j=[x_j>0],\qquad M_j=S_{j-1}S_j,\qquad N_j(t)=M_j(-t)
\]
with cyclic reflection and exterior zeros. Let g be the maximum
of one and the number of distinct length-k factors divided by k
over positive k without wrapping. Set
\[
              V=\max_{0\le j<n} g(M_j,N_{j+1}).
\]

**Theorem.** For even n,
\[
  \max_j g(M_j,N_j,M_{j+1},N_{j+1})=O((n+1)^3 V).
\]
Consequently the [two-mask counter](rank-local-pairs.md) finds
the period and pulse count from n alone in deterministic
\(\operatorname{poly}(n,V)\) bit work. We can also replace
\(V\) by the ratio on \((N_j,M_{j+1})\), since reversing and
rotating at the root adds at most one start per length. The
growth of V is open.

## A tick inside the reflected run

Fix a receiving site \(1\le j<n\). Put \(P=\sum_{v<j}x_v\).
In an occupied run of \(S_j\) with first and last ticks g and e
let \(h=x_j(g)\) and let s be the first hit of \(M_j\). Write
\[
             d=n-P(g-1),\qquad a=s-g,\qquad b=e-s+1.
\]
The hits continue through e. Indeed a positive left neighbor
persists while j stays occupied, and a drop requires a positive
left neighbor and an empty right neighbor. Thus the runs of
\(M_j\) give the intervals \([s,e]\) in order. Intervals in
the following formulas include both endpoints.

In increasing reflected coordinates, \(S_j(-t)\) has the
corresponding run
\[
                 [g+d,\ s+d+h-1].                           \tag{1}
\]
To see this, the [reflection clock](support-mirror.md#what-one-edge-sees)
on the left edge starts the birth tick \(g-1\) at \(g-1+d\)
in these coordinates. It writes 10 followed by h copies of
11. The following a copies of 01 are retained, and the final
b copies of 11 are erased. The next ordinary empty tick emits
a zero for the center. This proves (1), at all widths.

**The pivot \(s+d\) belongs to this run.** The distance through
its right endpoint, counting the pivot, is exactly h. Moreover
\(d+h=n-P(g)\le n-j\). The next run uses \(d+h-b\) since
the mass rises by one on each of the b hits.

## A scan using just the opposite pair

Write \(A=M_j,\ D=N_{j+1}\). At even width D alone locates
all nonsingleton runs of \(S_j(-t)\). On ticks with \(j+t\)
odd, D equals this support by the
[alternating sectors](rank-single-even.md#what-c-alone-gives).
Every occupied run starts and ends on the other parity.
Keep the indicated odd ticks with D one and their immediate
neighbors. Their union K is precisely the indicator of the
nonsingleton runs. Negating time preserves parity on the
even lap.

Scan in increasing t starting with d zero. On every A zero
leave d unchanged and set
\[
                         S_j(t)=K(t+d).
\]
Indeed the zeros between two A runs map by this translation
from just after the preceding reflected run through the tick
just before the new pivot. A singleton reflected run can
occupy only the pivot itself. The same argument applies from
the root and after the last run, where the final d returns
to zero.

On A ones set \(S_j=1\). On the first one s take h to be
the distance to the first K zero starting at \(s+d\), using
one if the pivot itself has K zero. This uses at most \(n+1\)
ticks of D lookahead. Add h to d on this first hit and
subtract one on **every** hit. The update gives the claimed
next d. The scan does not have to store a, which can be long.

Now read backwards and pass the recovered h from each first
hit s to the occupied ticks from g through s. Let \(d(t)\)
be the forward scan value before the step. On these ticks
\(P(t)=n-d(t)-h\), and elsewhere \(P(t)=n-d(t)\). This
recovers the true P everywhere. The
[edge emissions](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
give \(N_j\) from \(P-P'\). Finally
\[
 M_{j+1}(t)=
 \begin{cases}
     A(t+1)&A(t)=1,\\
     D(t+n-P(t))&A(t)=0.
 \end{cases}                                                \tag{2}
\]
At a hit, the right neighbor is present exactly when the
collision continues. At a nonhit the center is empty on
both readings or the [retained 01](support-mirror.md#what-one-edge-sees)
preserves the next support to its right. This proves (2)
at every width.

## Local cost and difficult intervals

For a target of length k supply the pair with \(3n\) extra
ticks on either side. Each scan needs \(O(n+1)\) choices of
boundary data. Supply parity, initial d and the previous A
bit for the forward scan. For the backward scan at most one
occupied run needs an h from beyond the right edge. We can
therefore recover P with n ticks to spare on either side.
Emissions from this enlarged interval cover the target
since their clock lies between t and \(t+n\). For the head
\(j=0\) read backwards to obtain the ordinary \(M_1\) at
negated times. From an initial head pile iterate
\(x'_0=1+x_0 M_1\), then emit its reflected mask and reverse
back. This uses the same margins. Charging \(6n\) boundary
starts separately gives the stated factor bound.

For the [mask counter](rank-mask-clock.md) there is a stronger
restriction at each arithmetic budget. Use F and H from the
[four-reading test](rank-disjoint-offset.md#more-than-two-words)
and E for the largest individual mask ratio. At even widths
it suffices to take H only over pairs consisting of one
ordinary reading and the **reflected reading on the other
cut**, in either order. The other coordinates may still move.
Then
\[
                      F\le \operatorname{poly}(n) E^4 H.
\]
Indeed in each template group keep the anchor of largest
period and just its opposite partner. For \(k\ge8n\) their
coordinates have at most \(2kH\) choices after reduction
modulo the template periods. These specify both raw inputs
with margins of \(4n\), since all their positions lie inside
the period windows. The reconstruction supplies the other
two raw masks on the target and its n following ticks. For
the other orientation reverse the padded words first, work
at increasing negated times, and reverse back. Supply initial
count residues separately to restore the annotations. This
costs polynomially many choices per coordinate pair. For
\(k<8n\) charge all \(k^4\) choices in a group. The number
of groups is \(O((n^2 E)^4)\), proving the claim.
