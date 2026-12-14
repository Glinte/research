# Two collision masks facing opposite directions

At **every width** the masks needed for one site can be taken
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

**Theorem.** At every width,
\[
        \max_j g(M_j,M_{j+1},N_{j+1})=O((n+1)^3 V).
\]
For all four readings at one site we have
\[
  \max_j g(M_j,N_j,M_{j+1},N_{j+1})=
    \begin{cases}
        O((n+1)^3 V)&n\text{ even},\\
        \operatorname{poly}(n,V)&n\text{ odd}.
    \end{cases}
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

## What survives at odd width

Again write \(A=M_j,\ D=N_{j+1}\) and put \(C=M_{j+1}\).
Consider \(1\le j<n\). At odd width the reflected support need
not be known. We first recover the list of h values, with at
most one ambiguity on a factor. This suffices to read C.

Write \(U=S_{j+1}\), \(v=U[g,s)\), \(u=U(g)\) and \(w=U(e+1)\).
The bit w is the next u since U persists across empty ticks
of \(S_j\). With \(p=s+d\), \(E=p+h-1\), the two words are
\[
     C[g,e]=v\,1^{b-1}0,\qquad
     D[g+d,E]=0\,1^{h-1}v .                                  \tag{3}
\]
The second formula follows from the
[third-bit rules](support-mirror.md#what-one-edge-sees) for
the h reflected 11s and the a retained 01s. D vanishes between
these runs, so \(D(E+1)=D(E+2)=0\), counting the first bit of
the next run if necessary.

By the [one-block rules](gap-transfer.md#all-choices-on-one-block),
if a is zero then \(u=[b>1]\), \(w=[h>1]\). Otherwise u and w
are the first and last bits of v. In particular \(D(E)=w\)
always. The word v avoids 00 and starts with one if nonempty
and \(h=1\), except for the special choice \(h=b=1,\ v=0^a\).
Thus each D word in (3) either vanishes or has its **first
one on the second tick** and avoids 00 from there through E.

### At most two lists of birth sizes

Compare occurrences of a common interval of A starts with the
same A bits, the same D bits through n+2 ticks past the
interval and the same d at its first start. Supply the previous
A bit to locate starts. Each next pivot is known once h at
the preceding pivot is fixed.

At the first disagreement the pivot p is common. Label the
two readings so that \(h_0<h_1\), hence \(E_0<E_1\). Reading
1 has its first one by \(p+1\le E_0+1\). The two zeros after
\(E_0\) force \(E_1=E_0+1\). Now \(D(E_1)=0\), and the first
one in reading 1 must be by \(E_0\), so \(D(E_0)=1\). The
next incoming bits are \(u_0=1,\ u_1=0\). The next d values
differ by one.

At the next A start the preceding reflected endpoints are
\(f,f+1\) and the pivots are \(p,p+1\), reusing p for this
new step. Use subscripts 0,1 again for the current quantities.
The reflected run starts are \(r_i=p+i-a_i\).

* If \(a_0>0\), then \(v_0\) begins with one. Thus D has ones
  from \(r_0+1\le p\) through \(r_0+h_0\). The first of these
  is the first hit after f. It is also the first hit after
  \(f+1\) and lies in the second reading's current run, which
  ends no earlier than \(p+1\). Therefore \(r_1=r_0\), giving
  \(a_1=a_0+1\). But \(v_1\) starts with zero, so
  \(D(r_1+h_1)=0\), forcing \(h_1>h_0\). This would give
  \(E_1\ge E_0+2\), impossible by the two zeros after \(E_0\).
* Hence \(a_0=0\) and \(b>1\) since \(u_0=1\). Then \(u_1=0\)
  forces \(a_1>0\) and \(h_1>1\). Reading 1 hits by \(p+1\).
  Reading 0 has zeros from \(f+1\) through p, so the first
  hit is at \(p+1\), giving \(a_1=1\) and \(h_0>1\). The
  ones there have length \(h_i-1\) in each reading. They are
  followed by a gap in reading 0 and the single bit \(v_1=0\)
  in reading 1. Thus \(h_0=h_1\).

The endpoints again differ by one and the outgoing bits are
again 1 and 0. Induction proves agreement of all later h values.
All comparisons use only D from the first disputed pivot through
two ticks after each current endpoint, covered by the margin
since \(d+h\le n\).

In a family of occurrences take the earliest disagreement. Its h
values have only two possibilities by the first comparison.
Comparing every pair across these two classes proves that the
whole family has at most two h lists. On full packed laps d
starts and finishes at zero, ruling out even this disagreement.

### Reading the ordinary right mask

On A ones use (2). For any zero t before the next start s let
f be the preceding reflected endpoint. Then
\[
     C(t)=D(t+d+h)\,[\,D\text{ has a one in }[f+1,t+d+1]\,].
\]
Indeed before g the indicator vanishes. From g through \(s-1\)
the D bit is the corresponding bit of v by (3), and a nonzero
v ensures a hit by \(g+d+1\). In particular we need no choice
of g for a wholly invisible run.

For length k supply the preceding A bit, one following A bit
and the D margin above. Supply the initial scan value d, which
is updated as at even width. For an initial partial zero gap
one bit suffices to report any earlier D hit since f. There
are at most two h lists for starts on the factor and at most
n choices of h for a zero gap whose start s lies beyond the
right endpoint. Thus \(O((n+1)^2)\) choices per padded opposite
pair recover C. Charging boundary starts separately proves
the first bound, using the head argument above for \(j=0\).

## All four readings using the preceding site

Put \(B=N_j\). The three fields \(A,B,(C,D)\) have **all
three pair projections** bounded in factor ratio by
\(O((n+1)^3 V)\).

* The scan gives \((A,C,D)\).
* Reversing the packed word and cutting at the root gives
  \((B,D,C)\) by the same bound.
* The scan at site \(j-1\) gives \((M_{j-1},A,B)\).
  At \(j=0\) the pair \((A,B)\) is constant.

Thus the [three-pair consequence of addition](rank-gap-odd.md#synchronizing-the-lengths)
and the factor-to-grammar bound there give the polynomial
four-reading bound. This uses all sites to pass from V to
the four readings, avoiding any need to locate the start
of an invisible run from one site's two masks.

## Opposite shifts for difficult intervals at every width

Take F for the original four annotated readings at j, at
any fixed arithmetic budget. For the shift test only, include
the preceding **ordinary** reading \(X=M_{j-1}\), using a
constant at the head. All five readings carry their usual
[annotations](rank-mask-clock.md#a-bounded-clock-comparison).
Use the [jointly witnessed shift test](rank-disjoint-offset.md#more-than-two-words)
with the following restrictions.

* The anchor and distinguished moving reading are one of
  \((A,D),(B,C),(X,B)\), in either order. The other three
  coordinates may move.
* The five words together must occur. Test difficulty only
  on the original four, at j.

Let H be the maximum list length with minimum one. Then
\[
                     F\le\operatorname{poly}(n)E^5 H^2 .
\]
This only uses shifts between opposite time directions on
neighboring cuts. The extra witness tape enters the proof
when the left reflected reading has the longer local period.
Neither F nor H has a known subexponential growth bound.

### Keeping a recovered phase

Fix dyadic k and group starts of difficult k-words by the
[template construction](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
on the five annotated readings. Use windows of length \(70k\)
and bins of k starts. Apart from \(O(k)\) boundary starts
there are \(O((n^2 E)^5)\) groups. Within a group every tape
has a template on \([-34k,34k)\). A target starts there
at some \(u\in[0,k)\).

Use two scales \(q=k,2k\). At scale q let p be a template's
least period on \([-8q,8q)\) and call \(u\bmod p\) its phase.
This fixes the word on \([-7q,7q)\) relative to the target.
For each allowed pair, given the phase on the tape of
larger period, there are at most \(2H\) choices on the other
tape. Ties can use either order.

Here are details of this use of the
[residue argument](rank-disjoint-offset.md#proof-of-2).
For the anchor l and moving tape i take \(p_l\ge p_i\).
If \(p_l\ge q\), put \(z_l=u_l,z_i=u_i\) and use the larger
test radii. Otherwise use their phases as z and the smaller
radii. Keep \(z_j=u_j\) on all untested tapes. With center
at the target minus \(z_l\), tape j has template coordinate
\(v-e_j\) at local tick v, where \(e_j=z_l-z_j\). This holds
on the test interval J with two extra q-tick margins by the
periods on the two reduced tapes and directly on the others.
The difficult target is inside \([0,2q)\) at both scales.

Within either sign of \(e_i\), keep one occurrence per
residue modulo \(p_i\). From the largest selected \(e_i\)
use the differences of offset vectors as shifts. These give
the required joint occurrences. Distinct selected differences
on tape i have magnitude below \(\min(q,p_l)\) and are
nonzero modulo \(p_i\). Such a difference is a period of
neither tested tape on I. With the larger radii I contains
the period windows, and with the smaller radii it contains
at least two full periods of each tape inside its window.
A period below q on either such repeated block must respect
the primitive rotation. Hence each sign costs at most H
residues. Since the anchor phase fixes \(z_l\), this proves
the claim.

### Two choices of pair

For \(k<8n\) charge all \(k^5\) coordinate vectors in the
group. Otherwise the phases of any one allowed pair
at scale \(2k\) cost at most \(2kH\) choices. They give both
words on \([-14k,14k)\). By the opposite scan they also give
the remaining right reading of their two cuts on
\([-10k,10k)\) at polynomial cost in n. This includes the
lookahead and initial residues for annotations. At the head
use the head scan or the known constant.

Any reading known on \([-10k,10k)\) fixes its phase at
scale k. Indeed two offsets giving this same word have
absolute difference below k, and if positive that difference
is a period on \([-8k,8k)\). Thus it is a multiple of the
least period by distinctness of the primitive rotations.

Now compare the periods at scale k.

* If \(p_C\ge p_B\), first choose \((A,D)\) at scale \(2k\).
  Recover C and hence its phase. This gives at most \(2H\)
  phases of B at scale k, finishing the target.
* If \(p_B>p_C\), first choose \((X,B)\) at scale \(2k\).
  Recover A. The known phase of B gives at most \(2H\)
  phases of C at scale k. On \([-7k,7k)\) use B and C in
  reversed order of time to recover D on the target, with
  fresh boundary data as in the even-width argument.

Either case costs \(\operatorname{poly}(n)kH^2\) per group.
Summing and dividing by k gives the bound.

## Checks

The [checker](rank-clock-opposite.py) enumerates local blocks
with gap length at most nine, \(b\le4\) and \(h\le5\). It
finds 11 distinct comparable pairs of tails from the pivot
giving a disagreement and 96 compatible block pairs in the
continuation case. Each satisfies the claimed restrictions.

On packed laps of widths 2 through 30 it tries the possible
h values using only the two masks and the packed boundaries.
Across 147,303 episodes it retains two lists after 9,700
prefixes. The final delay selects one list throughout. The
checker compares the recovered birth sizes and ordinary right
mask with literal sweeps. At even widths it also checks the
parity scan, the support and the reflected left mask.

    python3 rank-clock-opposite.py
