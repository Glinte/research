# Erasing all silent wait labels

On the packed lap at **every width**, the
[first-hit bound](rank-flux-blocks.md) still works after
changing every 4 back to 1. This includes isolated particles
waiting arbitrarily long before their only collision.
We also obtain all four predictions without distinguishing
a single discharge from several when both the initial and
final right support are positive.

## Results

Use inverse time from the packed root, with the return
excluded. At each receiving site \(j>0\), let L, S and U
be the support bits on the left, at the site and on the
right. A collision is a one in \(A=LS\). Each occupied
episode starts with pile h after z empty ticks and lasts
\(a+b\) ticks, with a ticks before the first hit and b
consecutive hits. Thus each run of ones in A gives one
episode. Use cyclic gaps, including the final empty ticks
in the gap before the first episode.

Use these bits on the episode list.

* u is U at birth and T is U just after the drop.
  Thus \(T_i=u_{i+1}\) by persistence in empty time.
* V denotes visibility, meaning \(h>1\) or u one.
  I denotes a **visible** episode with at least two
  discharges, counting ticks with U absent.
* Put \(Q=V[a+b>1]\) and \(W=V[a+h>1]\).
  **Silent episodes have Q and W zero**, even when \(a>0\).

On a visible sole discharge U stays present until the
last tick and the drop sends \(a+h-1\). On a multiple
discharge a is positive. Hence
\[
           Q=I\lor u,\qquad W=I\lor T,\qquad V=Q\lor W.
\]

For each edge take its individual A word labelled only
at the first hit of each run. As usual the score is the
maximum number of distinct nonwrapping k-words divided
by k over all edges and lengths, with minimum one.

**Prediction theorem.** Given the score E for labels
\((u,Q,W)\), all four [prediction words](rank-flux-visible.md#restoring-the-tick-tape)
and the full visible gap pair at each site have separate
concatenation grammars of size \(\operatorname{poly}(n,E)\).
In particular the tick history of support and incoming
collisions at each site is small in this sense. This
conclusion does not bound the cost of the last-discharge
test by itself.

**Counting theorem.** With the score D for labels \((u,I)\),
the existing FluxVisible counter computes the first packed
return, midpoint bit and physical pulse count from n alone
in deterministic \(\operatorname{poly}(n,D)\) bit work.
No gap or wait parameter is needed. A subexponential growth
bound for D on packed laps is open. See the [score comparison](local-history-measure.md#erasing-silent-waits)
for exact values and the [alignment theorem](rank-product-alignment.md#counting-the-packed-period)
for a counting bound using E.

Indeed \((u,I)\) gives \((u,Q,W)\) by a scan with one
step of context. It is equivalent to the B marking
with 4 erased. At \(I=0,\ b>1\) the first tick always
has right support. At \(I=0,\ b=1\) it has right support
exactly for a 2. At \(I=1\) the first hit has label 3
or 5 according to u.

We prove the stronger prediction result first. Carry any
fixed number of extra bits on episodes if both the forward
and reflected readings know the same bits. This includes I
when supplied, since I is reflection invariant.

## Delete all silent episodes temporarily

Call a grammar small if its size is polynomial in n and
the input score. Use the [factor and phrase bounds](local-history.md#4-bounding-the-number-of-phrases),
[grammar operations on lists](rank-multiple.md#three-readings)
and cyclic rotations. All constructions are size arguments
on genuine histories. The period is at most \(4^n\), so
counts and rotation offsets have \(O(n)\) bits.

On the receiver's full episode list two separate small
readings are
\[
      (R_i,b_i),\quad (J_i,h_i),\qquad
      R_i=z_i+a_i,\quad J_i=a_i+z_{i+1}.
\]
Both retain the common fields \(u,T,Q,W,V\) and any extra
bits as above. The first is obtained directly from A.
The second is its [reflection](rank-gap-odd.md#an-erased-clock)
in reverse order. Reflection swaps b with h, u with T,
and Q with W, preserves a, and reverses the empty stretches.

Delete **every** silent episode, counting its entire
duration as empty time. A silent episode has \(b=h=1\)
and U absent throughout. On A just erase its single hit.
Retain the number of deletions in each gap. All remaining
episodes are visible. Their lengths, phases and individual
amounts are unchanged. The plain outgoing mask \(C=SU\)
is unaffected.

The [bare summary proof](rank-flux-sole.md#the-bare-summaries)
applies verbatim with these deletions and Q, W supplied.
In detail the two readings know the same Q positions.
They both know the intervening deletion counts and
\(u,T,W\), since a deletion has zero right support
throughout and sends nothing. Group the runs of C across
single zeros. For a Q episode of length m following Z
ticks outside Q episodes, this gives the lengths
\(m'=m-1+u,\ Z'=Z+1-u\). The two anchor additions in
that proof use only these lengths, the common fields
and the incoming gaps in the two directions. I does
not occur in either equation. Thus separately on the
visible list we have small grammars for
\[
       (\hat z,a,b,u,T,Q,W,N),\qquad
       (\hat z,a,h,u,T,Q,W,N),
\]
where \(\hat z\) includes all deleted time and N counts
the deleted episodes in it. At a site with no visible
episode both lists are empty.

Inserting N placeholders with \(b=h=1\) gives separate
small words \((b,a^V)\) and \((h,a^V)\) on the **original**
episode list, where \(a^V=aV\). Use one constant run
if everything was deleted. At this stage the durations of
the individual silent waits are still missing.

## The sender's two readings

At site one a is always zero. Fix a receiver \(j\ge2\)
and call \(j-1\) its sender. Group runs of A across single
zeros, so each group begins at an episode i with \(R_i>1\).
There is at least one group since the first receiver
collision occurs no earlier than tick two. Each group is
one Q episode of the **sender**. This follows by the
same rule just used on C.

Use the sender's summaries, writing v for its initial
right support, M for its duration and H for its birth
pile at that Q episode. Let Z be the time strictly
between the previous Q and this one. Both readings give
Z by summing gaps and one tick for each intervening
visible non-Q episode. The forward sender has M, the
reflected sender has H. We never assume them together.

At the first receiver episode i of the group, both
sender readings give
\[
      c=R_i-1=Z+1-v,\qquad a_i=v\hat z_s,
      \qquad v=[a_i>0],
\]
where \(\hat z_s\) is the sender's preceding gap after
deletions. The first hit comes at sender birth if v is
one and one tick later otherwise. The preceding group's
last hit is one tick before its sender drop. If v is one,
the receiver was born from the immediately preceding
sender episode and waited through the intervening empty
stretch. That preceding sender sent positively, so no
part of this stretch was deleted. Every interior receiver
episode has \(R=1,\ a=0\).

For a group of r receiver episodes the sender has
\(r+1-v\) discharges and
\[
              M=1-v+\sum_{\rm group}(1+b_t).
\]
In particular the total \(P=\sum_{\rm group}(1+b_t)\)
is known on both the original forward receiver reading
and the forward sender reading. The sender does not
have to know r.

## Match excess zeros in the two directions

The issue is how to expand the sender's list, one entry
per group, on the receiver's clock, one entry per episode.
Put one token for each zero in excess of the first in
an incoming gap. Use two lists of the same length.

* In the forward list place \(R_i-1\) tokens at episode i.
* In the reflected list place \(J_i-1\) tokens at episode i.

The matching in cyclic order has a simple description.
Of the forward tokens at i, the first \(z_i-1\) are
at \(i-1\) in the reflected list and the remaining \(a_i\)
are still at i. Indeed the reflected count at i is
\(a_i+z_{i+1}-1\), in exactly that order. Rotate to the
same token in both lists. A cut through a run costs
only a grammar slice.

Write \(p_t,q_t\) for the corresponding episode positions,
lifted to count a full turn at the seam. Put
\[
      d_t=p_{t+1}-p_t,\qquad e_t=q_{t+1}-q_t,\qquad
      \delta_t=p_t-q_t .
\]
There are three separate small words. Forward receiver
gives d, reflected receiver gives e, and the sender gives
\(\delta\) by emitting \(1^{c-a_i}0^{a_i}\) per group.
Distances between successive occupied positions can be
counted at grammar joins, with zero distances inside a
repeated position. Use binary doubling for long runs.
The key identity is
\[
                      d_t-e_t=\delta_{t+1}-\delta_t.       \tag{1}
\]
[Addition](additive-history.md) gives these projections
jointly. Integrate the differences from one true initial
bit. The positive d entries end the groups, and the
value of d there is r. Count tokens and zero bits per
group to obtain c and the exact \(a_i\). Insert \(r-1\)
copies of \(R=1,\ a=0\) after its first episode.

We now have a small **joint** word \((R,a)\) on the
original episode list. We can retain the common fields
of the receiver readings using the addition
\[
                   R_{i+1}-J_i=a_{i+1}-a_i.              \tag{2}
\]
Keep R on the first and third inputs by canceling
coordinates, and keep the common fields on the first
two. Recover a from its differences. Its distinct values
are bounded by the size of its grammar, so the scan is
small. This also gives J. By the
[three-pair consequence of addition](rank-gap-odd.md#synchronizing-the-lengths),
\((R,b),(R,a^V),(b,a^V)\) give \((R,b,a^V)\), and
likewise \((J,h,a^V)\). Include the common fields in
R and J here.

## Keep the hit lengths with the recovered waits

Knowing \((R,a)\) separately from \((R,b)\) does not
by itself give a joint grammar. The exception that needs
attention is the first run in each group.

### Interior contributions

On the original list put
\[
  D_i=(b_i-1)[a_i=0,\ R_{i+1}=1]
      =(h_{i+1}-1)[a_{i+1}=0,\ J_i=1].
\]
The two predicates both mean \(a_i=a_{i+1}=0,\ z_{i+1}=1\).
Then \(h_{i+1}=b_i\) by the [unit-gap rule](gap-transfer.md#restrictions-from-the-preceding-cell).
On either side we may use \(a^V\) instead of a because
a silent episode has \(b=h=1\). Hence D is shared by
the two enriched receiver readings.

### The first run

Repeat (1) with one additional field X from the forward
reading. At the **last** forward token at i put
\[
                 X=(b_i-1)[a_i>0,\ R_{i+1}=1].
\]
Set it to zero elsewhere. At the **last** reflected token
at j put
\[
                 Y=(h_{j+1}-1)[a_{j+1}=0]
\]
and zero elsewhere. Again \(a^V\) suffices for both
definitions. The third input now uses the reflected
sender, which has \(\delta\) together with H on the last
token of each group. Set H to zero elsewhere.

On a token with \(d>0\), we have \(v=1-\delta,\ r=d\).
Write \(I_s=[r>1\ \text{or}\ v=0]\), the sender's multiple
discharge bit. Then
\[
                    Y=X+(H-1)I_s-(1-v).                  \tag{3}
\]
On tokens with \(d=0\) both X and Y vanish. Indeed a
nonzero Y at j needs \(a_{j+1}=0\). If \(z_{j+1}>1\)
it is on the last forward token at \(j+1\), and otherwise
on the last forward token at j.

For (3) take the group starting at i.

* If \(v=0\), its last forward token at i is the last
  reflected token at \(i-1\). The sender discharges
  immediately, so \(h_i=H-1,\ X=0,\ Y=H-2\).
* If \(v=1,\ r>1\), its last token at i is also the
  last reflected token there. The sender gains throughout
  the first \(b_i\) hits and then discharges, giving
  \(h_{i+1}=H-1+b_i\). Thus \(Y-X=H-1\).
* If \(v=1,\ r=1\), X is zero. When \(z_{i+1}>1\)
  the last forward token at i precedes the final
  reflected token there. Otherwise \(a_{i+1}>0\)
  because the next group begins. Either way Y is zero.

If the inputs include I, the sender knows \(I_s\)
directly and (3) is an ordinary extra coordinate of (1)
with the correction placed on group ends only. In the
prediction theorem the sender need not know \(I_s\).
Use the [conditional final addition](additive-conditional.md)
after (1), with the two-state running total \(\delta\).
The wanted X is the sum of Y from the reflected receiver
and a function of H and the previous result. This proves
that \(d,e,\delta,X\) have a small joint grammar even
in this case. Expand as before to \((R,a,X)\), placing
X at the first episode of the corresponding group and
zero on all others.

Repeat (2). Retain D as a common field of the two receiver
readings. Retain X on the forward and third inputs. Keep
the common episode fields as before. We get a small
joint grammar with R, a, D and X. For **every** nonfinal
episode in its group, \(b_i=1+D_i+X_i\).

### The last run

Use one letter per group. Let K consist of c, r and the
lists of D, X and all common episode fields in that group.
There are three small pairs.

* The last result gives \((K,a_i)\) for group start i.
* The original forward reading enriched by \(a^V\) gives
  \((K,P)\), since it sees every b, D and X.
* The forward sender gives \((P,a_i)\).

Apply the three-pair consequence to get all entries jointly.
Subtract the nonfinal \(1+b_t\) values from P to get the
last \(1+b_t\). Now all R, b and a values and the common
fields are determined within each group. To expand even
a very long group take a slice of the enriched forward
reading for its R, b and common fields. Attach a at its
first entry only, using zero elsewhere. There are only
polynomially many different group names. Thus the whole
episode list is small, including all silent waits.

## From the list to the counter

Restore the actual empty lengths \(z_i=R_i-a_i\).
Expand the empty, waiting and hit ticks by doubling.
The large ordinary birth bit is \(W_i[a_i=0]\) and
the silence bit is \(1-V_i\). This gives the full
[visible tick prediction](rank-flux-visible.md#restoring-the-tick-tape).
The reflection argument there gives the other three
predictions separately. For the gap comparison between
successive visible episodes take T at the first and
remember any silent episodes in between. If I is not
given, the **full visible gap list** is still available.
Selecting only gaps with I on both sides requires those
flags, or another way of locating them.

With \((u,I)\) given, the recovered list also puts 4 back
on exactly the silent first hits with \(a>0\). This proves
the counting theorem by the [block bound](rank-flux-blocks.md).
Alternatively use the joint \((a,I)\) on the visible list
for the [last-discharge test](rank-visible.md#two-fallbacks-for-the-last-discharge).
The reverse implication for the scores is a finite scan
of B, so the two sufficient conditions agree up to
polynomials on packed laps.

There is no induction of the grammar bound over the width.
All bare summaries use the original individual words. The
subsequent additions at a receiver use only these summaries
and the receiver's own readings.

## Checks

The [checker](rank-flux-tokens.py) takes only \(u,Q,W\)
with each run and the plain right mask. It reconstructs
the visible summaries, matches the two token orders,
checks (1) and (3) and the interior contributions, then
compares every recovered \((a,b)\) with literal sweeps.
The two sender columns H and P are used in separate steps.
On the packed laps through width 36 all comparisons pass.
At width 35 the nonhead senders supplied 517,268 groups
with 4,050,001 tokens. Of these 2,619,290 shifted by one
episode. The reconstruction found 63,685 silent waits
with positive a, with up to 5,522 receiver episodes in
a group and up to 86,242 tokens at one group start.

    python3 rank-flux-tokens.py
