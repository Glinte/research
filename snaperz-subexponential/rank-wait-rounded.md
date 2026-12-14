# Hiding silent waits with a rounded gap clock

Here is another choice of labels for the
[positive wait bound](rank-wait-positive.md). On a chosen
edge we can remove the positive-wait test P on a class of
silent runs. In exchange we test for **one empty tick**
on that edge and use a boundary bit on the preceding edge
when halving two odd lengths requires a carry. One may
choose the edges separately. The unaltered choice remains
available at every width.

We use the same underlying inverse packed lap. In an
occupied episode write a for the initial wait, b for
the final hit count, h for the initial pile and e for
the actual preceding empty length. Set
\[
 P=[a>0],\qquad Q=V[a+b>1],\qquad W=V[a+h>1],
 \qquad R=e+a,\qquad J=a+e_{\rm next}.
\]
V means visible. For a silent episode \(b=h=1\)
and \(Q=W=0\). Reflection reverses the episodes,
preserves a, swaps b with h and Q with W, and reads
J in place of R. Use cyclic gaps throughout.

## Choices of marks

In the incoming collision mask at each nonhead site
keep Q at every first hit. Normally also keep P. At
any chosen site of index at least two use the following
replacement. Use even parity in the rule below, or use
odd parity throughout the site instead.

* Change P to zero on any positive silent wait whose
  two neighboring episodes are **not positive visible
  waits**, with both adjacent empty lengths greater
  than one and both R and J of the chosen parity.
  Call the resulting bit p. The rule is reflection
  invariant. In particular \(pQ=PQ\).
* Keep \(E=[e=1]\). This bit is already given by
  \([R=1]\) when p is zero, and is one
  at \(p=1,R=2\).
  It need only be supplied on the other p ones.

For each such choice put a further mark at the site
immediately to its left, as specified below. All marks
are on first hits. Use the same separate numerical
word as before, one integer per positive **visible**
wait with no additional entries.

**Theorem.** For any choices the maximum factor ratio
of these marked masks and numerical words and the
[prediction score F](rank-flux-erasure.md) are bounded
by polynomials in each other and n. The polynomial is
independent of the choices. Thus for prediction one
can minimize the maximum ratio over all choices,
including the unaltered ones. This is a trade between
marks. There is no general claim that the unit-gap
mark is cheaper.

## A common deletion

Temporarily delete all positive silent waits and
all other silent episodes with neither neighbor a
positive visible wait. Include all their time in the
next empty stretch and retain the count N of deleted
episodes there. This is a common reduction for all
sites whether chosen or unaltered.

Both readings can perform it. Delete the episodes
with \(p=1,Q=0\) and also those with
\[
                 Q_i=Q_{i+1}=0,\qquad (pQ)_{i-1}=0.
\]
Indeed when \(Q_i=0\) and the next episode is not
a positive visible wait, \(Q_{i+1}=W_i\) by persistence
of right support. This applies also to a positive
silent wait. Thus the second test selects exactly the
silent episodes with neither neighbor a positive
visible wait. The deletions are reflection invariant.

On the **reduced** list write \(x_i\) for the new
empty stretch, \(R_i^0=x_i+a_i\) for the forward
zero length and \(R_i^1=x_i+a_{i-1}\) for the shifted
reflected length. All remaining positive waits have
Q and W one. All other episodes are ordinary, with
\(a=0\). The forward mask supplies
\((R^0,b,P,Q,N)\) and the reflected mask supplies
\((R^1,h,P,W,N)\). The N field needs the same shift
as the empty stretches.

Here is the extra mark promised above. On this
reduced list, at an ordinary episode immediately
**before** a positive one, keep W if the following
reduced empty length x is even. This is needed only
at sites with the replacement on the next edge.
The mark can be put directly on the original first
hit. The reflection of this rule gives Q at the first
ordinary episode **after** a positive one whenever
its preceding x is even.

The converse bound in the theorem follows at once
from the full \((R,a,b,P,Q,W)\) word supplied by F.
All choices of marks, including the reduced test
and the parity of J, use bounded scans, neighboring
letters or sums between delimiters. The numerical
word is a filtered list. In the rest of the proof
call a grammar small if polynomial in n and the new
score. We use the [factor bounds](local-history.md#4-bounding-the-number-of-phrases)
and [grammar scans](rank-multiple.md#three-readings).
As usual a list between consecutive delimiters can
be named by one letter. Each grammar join completes
at most one such list. All lengths here use \(O(n)\)
bits. We work up to cyclic rotation and may rotate
each resulting grammar back.

## What the outgoing groups still tell us

Use a sender and the receiver immediately to its
right. At a sender Q episode let m be its duration,
Z the intervening time since the preceding Q end up
to this birth, excluding the two endpoints, and v the
initial support on the right. On the receiver mask
join runs across single zeros, using its **original**
episodes. The [group rule](rank-flux-erasure.md#keep-the-visible-episodes-first)
gives one group per sender Q. With r receiver runs,
first zero length R and hit lengths \(b_1,\ldots,b_r\)
we have
\[
         v=P_1,\qquad R=Z+2-v,\qquad
         m=1-v+r+\sum_{j=1}^r b_j.
\]
Read \(v'=p_1\) instead, obtaining \(m',Z'\) from
these formulas. We always get \(D=Z+m=Z'+m'\).

If a true one was lost, then \(r=1,\ b_1=1\).
Indeed the hidden receiver episode was silent and
the following empty stretch exceeds one. In this
case \(m=2,\ m'=3,\ Z'=Z-1\). The sender made
a sole discharge, with zero transfer at the drop
because the next receiver birth did not follow
immediately. A sole discharge sends \(a+h-1\), so
this sender Q was **ordinary**. In particular v'
is correct on every positive sender Q. This
conclusion does not require the receiver to recognize
the missing marks.

The outgoing mask therefore supplies three useful
readings. At an unaltered receiver the same formulas
work with no loss.

1. With \(\bar m=2\) for \(m\in\{2,3\}\) and
   \(\bar m=m\) otherwise, it gives
   \((D,\bar m,\bar Z=D-\bar m)\) exactly.
2. On any sender Q the initial right support is
   one for ordinary episodes and \(v'\) for positive
   episodes.
3. On a changed edge it gives the exact
   \(f(Z+1)\), where \(f(d)=\lceil d/2\rceil\)
   for the even choice and \(f(d)=\lfloor d/2\rfloor\)
   for the odd choice. At a missing mark \(Z+1=R\)
   has the chosen parity and \(f(R)=f(R-1)\).
   Use \(f(d)=d\) at unchanged edges.

## The prefix argument with durations two and three identified

Work on a sender's reduced list. As in the
[positive record proof](rank-wait-positive.md#what-we-know-on-each-record),
cut after each positive wait. Let H name the full
\(R^0\) list of a record and all its Q bits except
the first if ordinary. Write s for this optional
first Q, zero if absent, and w for the final wait.
Two separately small words are \((H,s)\), including
also the b list on this reading, and \((H,w)\).
Indeed the record sums of \(R^0-R^1\) give the
difference of successive w's. Apply
[addition](additive-history.md) with the common
record lengths, integrate and expand the zero waits.
A second addition on \(R^0-R^1=a_i-a_{i-1}\)
retains P and the known Q bits. Two consecutive
ordinary episodes still have \(Q_i=W_{i-1}\)
across any deletions. A deleted silent episode has
right support zero throughout. With no positive
waits all a are zero and this step is unnecessary.

Encode each record by its list of \((\bar Z+1,\bar m)\)
on Q episodes. The two inputs together determine
this list. Sum \(R^0+1\) up to each Q, starting
fresh after a Q, and subtract w in the final sum.
These are the true \(Z+1\). Compute \(m=a+b\)
and then round.

For fixed H the first letter determines s. At
an optional first position, s one gives
\(\bar Z+1\le R^0_1+2\). With s zero the first
sum includes another term \(x_i+1\ge2\), so
\(\bar Z+1\ge R^0_1+3\). The number of letters
is now known, giving a prefix code on these lists
with length ratio at most two. The list also gives
w. On the final Q recover \(G=Z+w\) from H and s
by the same sums without subtraction. Use \(G-Z\)
when the final \(\bar m>2\). Otherwise w is
one, since positive waits cannot equal two by
the [empty-length exclusions](gap-transfer.md#restrictions-from-the-preceding-cell).

The [projection prefix theorem](rank-prefix-code.md#decoding-just-a-function-of-the-two-inputs)
now gives s and w jointly with H. Expand the records
to obtain \((a,Q)\), using a slice of the Q list
and changing only the final wait. As in the
[split proof](rank-flux-erasure-split.md#obtain-the-two-inputs-to-the-claim)
add \(R^0-R^1=a_i-a_{i-1}\) with Q kept on the
forward and wait readings, retaining N on the gap
readings. Repeat with the reflected wait list for W.
This yields the separately small words
\[
               (R^0,a,Q,N),\qquad (R^0,a,W,N).
\]

## Joining Q and W on a rounded clock

Both preceding words know the mandatory Q positions.
These are the positive episodes and every ordinary Q
except a first ordinary immediately after a positive.
For the W reading this uses \(W_{i-1}=Q_i\) at
consecutive ordinary episodes. Between successive
mandatory ends, excluding the previous end and
including the current one, there is at most one
optional position, at the beginning.

For this segment let K name the list of
\((R^0,a,N)\) together with the mandatory and optional
positions. Retain the extra reflected mark, taken
as zero outside its specified condition, in the W
reading above. Indeed when making that addition we
can cancel an extra coordinate with this same mark
on the forward mask and its reflection. On the
forward mask it is just Q restricted to ordinary
episodes after a positive with even x, since here
the ordinary episode gives x directly. On the
reflected mask it is the extra mark itself.

Without an optional Q the segment contributes
\(f(d)\) ticks to the new clock, with
\(d=\sum(x_i+1)\). With the optional Q it contributes
\(f(d_1)+f(d_2)\), where \(d_1=x_1+1\) and
\(d_2=d-d_1\). These lengths are all positive.
**Both readings know the segment length** even if
only the first knows the optional Q bit. For halving,
the two answers agree unless both parts are odd.
Then \(x_1\) is even and the extra reflected mark
supplies that bit on the W reading. With the identity
function there is no exception.

Use the [three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
on this clock. Put K at the segment end, with blanks
elsewhere. Set an indicator B at each Q end, with
distances \(f(Z+1)\). Indeed the intervals summed
between Q ends use only one tick per intervening
ordinary singleton. The three words are

* K with B, from the Q reading,
* K with the segment's W list at its end, from
  the W reading,
* B with \(v'\) on its ones, from the outgoing mask.

The clock can be expanded by binary doubling with
at most one extra marker per segment. Given K and B
together, either auxiliary reading determines the W
lists up to one boundary bit. From the last reading,
at a positive episode use W one. At an ordinary
episode use the initial right support of the next
episode. This is zero off Q, one at an ordinary Q,
and \(v'\) at a positive Q. The extra marker, if
present between two mandatory ends, can only be
the optional Q in the segment. On an arbitrary
clock interval the first K may lack its preceding
marker context. To determine W *within* that segment
one never needs the first episode's own Q bit. The
final W in the last complete segment can be supplied
as one bit. These observations justify the bounded
ambiguity for arbitrary factors required by the lemma.

We thus know K, B and W jointly. Between two
successive K letters the presence of the extra B
resolves the optional position. Expand the segments
to obtain \((R^0,a,Q,W,N)\). One can slice the
original gap and known-Q list, editing only the first
Q and at most two W positions. Indeed except at a
positive episode itself W can only be one immediately
before a Q. If there are no mandatory Q episodes
there are no Q's, hence no W's by reflection, and
the result is immediate.

Finally apply the [Q record argument](rank-flux-erasure-split.md#restoring-the-unreduced-clock)
to attach b. For clarity take one record up to each
Q after the preceding Q. Let A name the list of
\(R^0,P,Q,N\) in the record. We have three readings
on this list of records.

* The forward mask supplies \((A,D)\).
* The last result supplies A with the a and W lists.
* The outgoing reading supplies D with
  \(\bar m,v'\).

With A and D the last reading recovers the a and W
lists up to a boundary bit. At the final Q use
\(a=G-(D-\bar m)\) for \(\bar m>2\), with
\(G=\sum(R^0+1)-1\), and \(a=P\) for \(\bar m=2\).
Internally a vanishes. Recover W by the preceding
support rule. The three-reading lemma gives the
joint result, and \(b=D-G\) at the final Q with
\(b=1\) internally. Record slices with edits at
the last two entries suffice. When no Q occurs
all b are one.

We have obtained the reduced \((R^0,a,b,Q,W,N)\)
word. Reverse for the h version and delete remaining
silent singletons. This gives both
[visible summaries](rank-flux-erasure.md#keep-the-visible-episodes-first).
In particular both know Z on the sender Q list
and the gap z from the preceding **visible** end
to the current Q birth. The first knows m and the
second the birth pile H on this same list. Both
know W. The h version covers even a visible
one-tick episode, by reflection before deleting
any remaining silent singleton.

## Restoring the missing P bits

It remains to show that the full original marked masks
are small. This is needed only at changed receivers.
Use their **unreduced** incoming run lists, with
\(R=e+a,\ J=a+e_{\rm next}\) as before.

Both receiver readings see the same group boundaries.
In forward order a run starts a group when \(R>1\).
In reflection one knows \(e=1\) from the neighboring
E mark. If so, a group starts exactly when p is one,
since a hidden wait has \(e>1\). If \(e>1\) the
run always starts a group. Both readings also know
the run count r and the first p and \(pQ\) in each
group, since these are reflection invariant.

At a group let \(a_1\) refer to the first receiver
wait. All other waits inside the group vanish.
Use the sender's W on the corresponding Q episode.
As in the [gap calculation](rank-flux-erasure.md#reinsert-the-silent-episodes),
\[
                a_1=vZ-K,\qquad K=Z-z .
\]
Indeed v one means the receiver waited through the
last sender empty stretch z. No silent sender
episode can intervene after a positive transfer.
Any intervening visible non-Q episode is a singleton
that sends positively. Thus if v is zero, K vanishes.

Write T for the positive transfer bit at the sender
drop. The receiver knows T by testing for a unit
empty stretch before the next group's first run.
The last run ends one tick before the sender drop,
and a transfer there produces exactly this unit gap.
This uses E also when the next group starts with
a positive wait.

Now use
\[
 \begin{split}
   F_0 &= p_1[r>1\ \text{or}\ T=1],\\
   A &= F_0(R_1-1),\\
   B &= [W=0]Z-K .
 \end{split}
\]
The two receiver readings share \(F_0\). The forward
one supplies A, and each sender summary supplies B.
We claim
\[
                  a_1=A+B,\qquad v=F_0\lor[B>0].          \tag{1}
\]
On a sender Q, W is zero exactly for a sole discharge
with T zero. A sole discharge here has \(v=1,r=1\).
Every missing P one is of this kind. Thus \(F_0=vW\),
giving \(A=vWZ\). This proves the sum. When W is
zero, B equals \(z>0\). Otherwise \(B=-K\le0\).
This gives the second identity.

For consecutive groups let U sum R from just after
the previous first run through the current first
run, and let V sum J from the previous first run
through just before the current one. Telescoping
and (1) give
\[
                   U-A+A_{\rm prev}-V=B-B_{\rm prev}.
\]
Apply [addition](additive-history.md) once with
each sender summary. Retain the shared r, \(F_0\),
p and \(pQ\) fields on the receiver readings.
Integrate B from one true value, using only the
distinct B letters from the sender. This gives v
in both results.

Here are the additional steps to get the receiver
hit lengths jointly, even when a group is very long.

1. With the forward sender retain D on both sender
   and forward receiver. The latter gets D from
   \(Z'+m'\). By a [conditional final addition](additive-conditional.md)
   retain \(R_1=Z+2-v\), a field of the forward
   receiver determined by the sender's Z and the
   already aligned v. Now \(Z=R_1-2+v\), hence m
   from D.
2. With the reflected sender retain \(R_1\) in the
   same way. Also retain \(X=[r>1]p_1b_1\) in the
   same conditional vector. Put \(I=[r>v]\), the
   multiple-discharge flag. By the
   [first-discharge rule](rank-flux-waits.md#additional-fields)
   \[
                   X=[r>v]h_{1+v}-I(H-1),
   \]
   using zero for the first term when \(r\le v\).
   Here \(h_{1+v}\) is the corresponding receiver
   birth pile on its reflected reading. For v zero
   the immediate first transfer is \(H-1\).
   For v one and \(r>1\) it is \(H-1+b_1\).
   For a sole discharge both terms vanish.
3. In both additions keep the list of
   \(b_2,\ldots,b_{r-1}\), and also \(b_1\) when
   \(r>1,p_1=0\), on both receiver readings.
   At such positions j the adjacent waits vanish
   and the next gap is one, so \(b_j=h_{j+1}\) by
   the [unit-gap rule](gap-transfer.md#restrictions-from-the-preceding-cell).
   A missing P cannot occur at a group with
   \(r>1\).
4. The forward receiver knows D and X together.
   The [three-pair lemma](rank-gap-odd.md#synchronizing-the-lengths)
   joins them to the common result with \(R_1,v\)
   and the interior lists. This gives m and all
   nonfinal b values. Subtraction in
   \(m=1-v+r+\sum b_j\) gives the final one.

Each resulting name determines a whole forward group
with original R, b and the full P and Q labels.
Internally \(R=1,P=0,Q=[b>1]\). At the start we
know \(P=v\), and Q follows from \(pQ\) for positive
waits or from b otherwise. Slice the original mask
and restore its first P, discarding the extra labels.
This proves the claimed grammar bound on every
original M. The [positive wait theorem](rank-wait-positive.md)
now gives F. Neither the summaries nor the restoration
step require induction through the sites.

## Checks

The [literal checker](rank-wait-rounded.py) verifies both
parity choices on the packed laps of widths 2 through 36.
It tests the common deletion, prefix and segment lengths,
recovery of the W bits, and both sums in (1). It also
checks the group partitions, telescoping identity and
all recovered hit lengths against the inverse columns.

At width 35 there are 63,685 silent waits. The even
choice hides 14,898 of them, including 3,640 at forward
gaps longer than five where the
[short-gap rule](rank-flux-sole.md#a-short-gap-rule)
alone does not give P. The odd choice hides 1,027, all
at such long gaps. Across the changed edges there are
66,650 unit marks with p one and gap above two, and
416 extra W ones at the preceding sites. Only 110 of
the latter correspond to an actual carry with two
odd lengths. At this width using the new marks
everywhere increases the number of marked ones.
These counts give no comparison of factor ratios.

    python3 rank-wait-rounded.py
