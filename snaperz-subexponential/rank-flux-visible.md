# Visible episodes at every width

The [multiple-discharge counter](rank-multiple.md) extends
to odd widths. A unit pile can now wait a long time with
both neighbors empty. It sends nothing, so all those ticks
belong to a **single gap** for the purpose of verification.

For a bound on this same counter using only individual
edges, see the [first-hit block theorem](rank-flux-blocks.md).
The two bounds are [different on open strips](rank-flux-separation.md).

Use inverse time from the packed root, with the return
excluded. At a site \(1\le j<n\) write
\(L,S,U\) for the left, central and right occupancy bits,
with exterior zeros. Put \(A=LS\) and \(C=SU\).
For each positive run of S, called an episode, use

* z empty ticks preceding it, cyclically,
* h particles at its first tick g,
* a initial ticks with A zero and b final ticks with A one.

The b ticks are one full A run. A discharge is a tick of
the episode with U zero. The last discharge ends the
episode and is called the drop. Write \(u=U(g)\).

## The bound

An episode is **silent** when \(h=1,\ u=0\). It stays at
one with U zero until the left neighbor arrives, then
drops immediately, so \(b=1\). All others are visible.
The [outgoing flux rule](rank-column-flux.md#the-outgoing-reading)
shows that a visible episode has nonzero outgoing flux
at every tick except possibly its drop.

On the individual A mask at each site make just these
changes, leaving all other ticks unchanged.

| Episode | Change |
|---|---|
| Visible, \(a>0\), sole discharge | Change the first A hit to 2 |
| Visible, \(a>0\), multiple discharges | Change the first A hit to 3 |
| Silent, \(a>0\) | Change the zero at g to 4 |

Let E be the largest factor ratio of these individual
words. This is the maximum of one and the number of
distinct nonwrapping k-words divided by k over all sites
and positive k. Write I for the indicator of a **visible**
episode with multiple discharges. These are exactly the
episodes marked 3, since a discharge during the b ticks
ends the episode.

List the visible episodes in order at each site without
wrapping at the root. Consider only consecutive entries
both having I one. For each such gap use

* H indicating at least one silent episode in between,
* T indicating a positive transfer at the preceding drop.

Let D be the largest factor ratio of these pair words.
One can also take the cheaper [binary scanner scale](rank-disjoint.md#a-check-on-one-interval)
on just these words, as in the [even gap bound](rank-multiple-gaps.md).

**Theorem.** From n alone the all-width counter FluxVisible
in [rank_visible.py](rank_visible.py) finds the first packed
return, midpoint bit and physical pulse count in deterministic
\(\operatorname{poly}(n,E,D)\) bit work. Neither parameter is
needed as input. Proving both are \(\exp(o(n))\) on packed
laps is open.

At even widths 4 never occurs and 2 can be restored by
testing for an even run length without a 3. Thus this
recovers the earlier sufficient condition up to polynomial
factors. The [open strip examples](rank-gap-strip.md)
explain why the gap condition deserves separate attention.

## Moving a wait into the preceding empty stretch

Call a grammar small if its size is polynomial in n and E.
Each marked mask has a small grammar by the
[phrase bound](local-history.md#4-bounding-the-number-of-phrases).
In particular both marked A and marked C are individually
available in this size argument. The counter need never
construct them.

Let \(\ell=a\) on a silent episode and zero on a visible
one. Use the auxiliary lengths and bits
\[
  \hat z=z+\ell,\qquad d=a-\ell,\qquad
  m=d+b,\qquad P=[d>0],\qquad Q=[m>1],\qquad W=[d+h>1].
\]
This keeps endpoints fixed. Each silent episode is shortened
to its final tick. This is a change of lengths in the proof
only. The counter checks the actual ticks.

[Discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
reverses episodes, swaps b and h, and exchanges transfer
amounts with the preceding C run lengths in reverse order.
Silence means precisely that both lists are identically
zero. Reflection therefore preserves silence and I.
It preserves a and reverses the empty stretches by
[reflection on units](rank-gap-odd.md#an-erased-clock).
Hence it preserves \(\ell,d,P\) and exchanges Q and W.
Visibility is exactly \(Q\lor W\). Indeed if \(d=0\)
and \(b=h=1\), either the episode was shortened or it
drops on its first tick with U absent.

Here are three separate readings.

1. Marked A gives \((R_i,b_i,P_i,I_i,\ell_i)\) on
   episodes, with \(R_i=z_i+a_i=\hat z_i+d_i\).
   A 4 in the gap gives the distance to the first hit,
   which equals \(\ell_i\). Also \(Q_i=P_i\lor[b_i>1]\).
2. Reverse that list into corresponding episode order.
   It gives h in place of b and \(a_i+z_{i+1}\) in place
   of R. Subtract \(\ell_i\) and add \(\ell_{i+1}\) to
   the latter to obtain
   \[
                         J_i=d_i+\hat z_{i+1}.
   \]
   Changing just one end here would give a wrong length.
3. Marked C locates every Q interval exactly, giving
   m, u, I and the time distances between its endpoints.
   To see this, group C runs across single zeros only.
   Every visible nonfinal discharge sends positively, so
   the next tick has C one. A visible episode of length
   greater than one thus has C hits and the last is
   immediately before the drop. Distinct groups have at
   least the drop and an empty tick between them.
   For a group's first hit t, inspect whether the **right
   site's** episode has positive a, given by a 2 or 3
   there or a preceding 4 in that mask gap. If so, U
   was present at \(t-1\), S was absent, and \(g=t,u=1\).
   Otherwise U was born at t by a positive discharge
   from the center, so \(g=t-1,u=0\). A still earlier
   tick in this episode would have C one immediately
   before that discharge. The group's interval now
   gives I by counting zeros. At the exterior C is zero.

All cutting, naming of lists, cyclic rotations and fixed
amounts of neighboring context use the same grammar
operations as in the [three readings at even widths](rank-multiple.md#three-readings).
In particular a long silent length counts as one symbol
and only polynomially many distinct lengths occur.

## Recovering the information needed at births

The extra bit we want on a P episode is
\[
                        v_i=P_i(1-P_{i-1})u_i .
\]
This will recover W on the other episodes, without asking
for the exact h together with A. For any episode with
\(I=0\),
\[
             u_i=Q_i,\qquad u_{i+1}=W_i .
\]
For a silent episode both are zero. Otherwise the sole
discharge sends \(a_i+h_i-1\), and U persists through
the following empty ticks. In particular v is automatic
except at I episodes.

Here are the changes to the [three-layer proof](rank-multiple.md#three-equations)
that attaches v. When I is absent altogether skip this step.
Use records from an I episode numbered 0, exclusively,
through the next I episode numbered l, inclusively. Include
the cyclic record. In the two A readings keep P and
\(\ell\) lists as common fields. In the third reading use
the marked C groups just located.

The first reading knows all Q positions. The second knows
the same list with **at most position 1 omitted**. Every P
position has Q one. For an interior position \(t>1\) with
\(P_t=0\) the preceding episode has I zero, giving
\[
                Q_t=u_t=W_{t-1}=P_{t-1}\lor[h_{t-1}>1].
\]
This last disjunction is needed at odd widths. Let B be
the list of guaranteed Q positions, omitting 1 if \(P_1=0\).
The number of Q groups from C is \(|B|\) or \(|B|+1\),
so it resolves the one ambiguity.

For clarity the identities underlying the layers are
\[
 \begin{aligned}
 R_t-J_{t-1}&=d_t-d_{t-1},\\
 R_t+b_t-J_{t-1}-b_{t-1}&=m_t-m_{t-1}.
 \end{aligned}
\]
The distance between successive Q endpoints is still the
sum of \(R_t+b_t\) over the intervening steps. Thus the
[three equations](rank-multiple.md#three-equations) apply
literally with B for the guaranteed list, d for a, and
\(\hat z\) for z. Their first layer recovers the Q positions
and final m. Their second recovers all m, using \(d_1=0\)
in the optional slot. Their third attaches the J list.
Between Q positions the intermediate lengths m are all one,
so all but the first \(\hat z\) are the corresponding J
values. Subtraction from elapsed time gives the first
one, hence d up to the penultimate episode.

To attach v at the end of each record use the
[three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings).
The joint output contains both of the following fields.

* The first field consists of l, B, the P and \(\ell\)
  lists and \(J_0,\ldots,J_{l-1}\).
* The second consists of the Q lengths with endpoint
  distances, including the initial Q length.

They reconstruct the preceding quantities. The reflected
reading supplies the first field with \(h_{l-1}\), and C
supplies the second with \(u_l\). When \(P_{l-1}=1\)
the wanted bit vanishes. Otherwise \(u_l=[h_{l-1}>1]\).
Thus either extra value determines v given the fields.
The lemma attaches v with polynomial cost. Adjoin the next
record to recover the last d, and b by subtraction. Each
name now specifies its original marked A piece, including
the locations of the 4 symbols. Expand by taking an original
grammar slice for that piece and attaching v at the last
run. The other v bits follow by a finite scan.

When \(P_i=1\), W is one. When \(P_i=0\), I is zero, so
\(W_i=u_{i+1}\). This equals \(v_{i+1}\) if \(P_{i+1}=1\)
and \(Q_{i+1}\) otherwise. Now marked A carries Q and W,
and the reflected reading can also locate Q.

## Restoring the tick tape

Apply the [visible history argument](rank-visible.md#recovering-the-history-of-the-site)
with the Q positions as anchors, d in place of a and
\(\hat z\) in place of z. Both A readings know the anchors.
Keep P, I, Q, W and the \(\ell\) lists as common fields.
More explicitly, with w intermediate unit episodes, write
\[
       Z_i=w+\sum_{t=1}^{w+1}\hat z_t,\qquad
       G_i=Z_i+d_i,\qquad K_i=Z_i+d_{\rm prev}.
\]
Here i indexes anchors and prev is the preceding anchor.
Forward A gives G, reflected A gives K by the corrected J
formula, and C gives Z and m. The two additions there are
\[
  G_i-K_{i+1}=Z_i-Z_{i+1},\qquad
  \hat z_1[w>0]+\sum_{t=2}^{w+1}\hat z_t=(Z_i-w)[w>0].
\]
They attach the d values and all intervening \(\hat z\)
lengths. As in that argument, each named piece can use a
slice of the original marked A grammar for the intervening
unit episodes. Each has \(d=0\) and its occupied ticks start
at the 4 if present, or at the hit otherwise. Put the anchor
at the recovered start, then rotate back to the root.
If there are no anchors every episode is of the unit type
and the same direct reading suffices.

This constructs a small grammar for the actual tick tape
\[
      X=(S,S',A,F),\qquad
      F=\begin{cases}
           [\text{silent}] & S=1,\\
           [x'_j>1,\ L'=1] & S=0 .
         \end{cases}
\]
Indeed the second mark is \(W(1-P)\) at a birth step.
For a silent wait it is zero even though \(a>0\).
The [other three predictions](rank-visible.md#four-predictions)
are unchanged. Births use the reversed A run lengths. Ends
use the reversed X summaries with b for h. Transfers use the
reversed C run lengths at visible discharges from the next
X. Silence is reflection invariant, so filtering is valid.

## Verifying arbitrary offers

Use the [visible checks](rank-visible.md#checking-the-proposals)
with these changes, including on partial episodes.

* On occupied ticks keep F constant in an episode. When F
  is one, require a unit birth and A exactly at the drop.
  Compare large ordinary birth marks on empty ticks against
  the completed \((a,h,V)\) records by testing \(a=0,h>1\).
  On a continuing episode use the observed absence count.
  At a fresh arrival at the horizon use the already checked
  left pile there. The head and exterior have fixed tapes.
* The outgoing reading still gives
  \(V(t)=C(t)\lor (1-U(t))U(t+1)\lor C(t-1)\) with zero
  preceding C at the root. Compare visible ticks and visible
  drops. At the endpoint of the offer only a continuing
  **visible** episode needs the continuation flag. A silent
  wait stays in the current gap even if the offer ends
  midway through it.
* Off V both C and the right birth bit vanish, and a right
  drop requires C. Hence U stays constant through such a
  gap. The leading value is zero. In any other gap containing
  silent ticks require T zero. This proves U absent on every
  silent tick. The unit pile therefore waits exactly as
  proposed. Its unfinished state has pile one, age equal
  to observed absence and no visible discharge.
* The original amount equations are unchanged on V. The
  fallback using \((b,I)\) on visible episodes is small
  by the marked A reconstruction. The [reduced gap check](rank-multiple-gaps.md#why-the-other-gaps-are-local)
  still applies. On V, Q tests actual length greater than
  one, W tests \(a+h>1\), and both are read on X. A sole
  discharge on the left forces \(T=W\) there. A sole
  discharge on the right forces T equal to Q there.
  These implications hold before checking silence. The
  joint grammar of H, I, Q, W is small by filtering the
  marked runs. Hence only the stated I-to-I comparisons
  need the scanner bound. The final incomplete gap is
  compared directly.

These checks include every positive transfer, and the head
test still excludes any intermediate packed return. The
[prediction and refinement argument](rank-visible.md#cost-and-checks)
therefore gives the claimed cost. Width one returns in one
step with midpoint bit zero.

## Reproduction

The [independent decoder](rank-flux-check.py) checks the
separate readings, three layers, reconstructed lengths and
birth marks on the scalar laps at all widths through 36.
At width 35 it found 63,685 silent waits with positive a,
the longest having \(a=9868\). Of 199,723 records, 6,773
needed the optional Q position. The [counter tests](test_rank_visible.py)
include every prefix through width 15, one-field corruptions,
short offers and compressed repetitions.

    python3 rank-flux-check.py
    uv run --frozen pytest -q test_rank_visible.py
    python3 -c 'from rank_visible import FluxVisible; c = FluxVisible(); print(c.packed(21), c.work)'

At width 21 this found period 1,874 and midpoint bit one.
It copied 1,137 ticks and calculated 737 directly. The
[measurements](local-history-measure.md#marked-masks-and-retained-gaps-at-every-width)
give E and the full D at eight widths, separately from
these run statistics.
