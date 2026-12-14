# Erasing sole-discharge labels on longer collision runs

On the inverse packed lap, at every width, the first-hit
label 2 in the [visible proof](rank-flux-visible.md) can
be restricted to **runs of length one** given one extra
bit on label 3. There is also a deletion using no extra
bit that works on any bounded number of consecutive sites
at a time.

Use the notation of that proof. At a nonhead site write
\(A=LS\) and \(C=SU\) for the incoming and outgoing
collisions. A positive episode starts with h particles,
has a initial ticks without A and ends in a run of b hits.
Write \(u\) for U at birth and T for a positive transfer
at the drop. The multiple-discharge flag I is restricted
to visible episodes.

The [first-hit](rank-flux-waits.md) labels on A are 1 for
\(a=0\), 2 for a visible episode with \(a>0\) and one
discharge, 3 for \(I=1\), and 4 for a silent episode
with \(a>0\). Other hits stay at 1. We call 2 the sole
label. Count factor ratios without wrapping and take at
least one as usual.

## A short-gap rule

Let R be the number of zeros before a run of hits, using
the underlying binary A and taking gaps cyclically. Then
\(R=z+a\) for z the preceding empty length. Neither z
nor a positive a can equal 2 or 4 by the
[empty length exclusions](gap-transfer.md#restrictions-from-the-preceding-cell).
Thus for \(R\le5\) we have \(a>0\) exactly for even R.
All the criteria below can omit the remaining 2s at
these short gaps. First restore those specified by the
criterion using R and the known 3s and 4s. Do this before
deleting any waits.

### Carrying a known transfer forward

We can also omit some long-gap unit labels and some u
bits on the 3s. Use the actual episode list before deleting
waits. If the preceding T is known, it equals the current
u. Use zero at the root. This gives the extra bit on 3
or decides between 1 and 2 at an otherwise unresolved
unit run. Indeed with \(b=1\) a 1 has u zero and a 2
has u one.

Propagate T by the following rules. Leave it unknown at
all other positions.

* A known 2 sends positively since \(a+h>1\). This
  includes the inferred 2s on short gaps even for
  \(b>1\). A 4 sends nothing.
* A 3 with \(R=2\) has \(z=a=1\). The first tick must
  discharge, so u is zero and the pile resets to one.
  The remaining b ticks start with left support present,
  so T is zero. A 3 with \(b=1\) instead has T one.
  Its last discharge follows a collision and sends the
  length of that final collision run by the
  [last discharge equation](rank-visible.md#amounts).
* At \(R=1\) after the first episode, T is one if the
  preceding run had more than one hit. It is zero if
  that run had one hit with label 1. In fact the current
  episode has \(a=0\) and sends \(h-1\). By the
  [unit-gap rule](gap-transfer.md#restrictions-from-the-preceding-cell)
  h is at least the preceding b and equals it if the
  preceding episode also had \(a=0\).

These are finite scans with a pending state for an
unknown transfer. In particular no reading of an erased
long-gap label at \(b>1\) is used. Erasing and restoring
the specified bits both have polynomial grammar cost.

## The bare summaries

Use these two separately compressed words at a site.

* On A erase label 2 at \(b>1\), retain every 3 together
  with u there, and retain every 4 **at the first hit**.
* Use plain C, without any extra bits.

The head has fixed support. The right exterior supplies
zero C. Call a grammar small if its size is polynomial
in n and the individual factor ratios above. The usual
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
and [operations on lists](rank-multiple.md#three-readings)
apply. These are size arguments on genuine histories.

Delete each whole episode with label 4, counting all of
its ticks as empty time. On A this just sets that hit to
zero. On the surviving list let z include the deleted time
and let N count the deleted episodes in this gap. Put

\[
       m=a+b,\qquad Q=[m>1],\qquad W=[a+h>1].
\]

**Claim.** There are small grammars for each of the
following summaries on the surviving list, separately.

\[
\begin{aligned}
       &(z,a,b,Q,W,I,u,T,N),\\
       &(z,a,h,Q,W,I,u,T,N).
\end{aligned}
\]

In particular the bare X tick tape is small, including
the large ordinary birth mark and the remaining silent
unit ticks. One can retain the counts N at the births.
This claim supplies no individual positions of the
deleted episodes within a gap.

### Reading the anchor list on both sides

The reduced A gives Q and I. Indeed \(b>1\) gives Q,
as do labels 2 and 3. At \(b=1\) the surviving label 1
gives Q zero. On an unflagged episode \(u=Q\), including
the remaining silent singletons. On I we have u directly.
Thus this reading also gives T by the next u, since U
persists in empty time and is zero throughout any deleted
wait. It gives \(R=z+a\) and N directly. These are now
the gaps of the bare list.

[Reflection](rank-flux-waits.md#delete-whole-waits-at-the-sender)
reverses this list, preserves a and I, swaps b with h,
and exchanges Q with W. It swaps u and T. Indeed the
first collision length at the right edge is positive
exactly for u one and is the reflected last transfer
amount. The gap before an episode becomes the gap after
its partner, including every deleted episode in reverse
order. Consequently the reversed reading gives
\(J_i=a_i+z_{i+1}\) and \(N_{i+1}\) in place of
\(R_i,N_i\). It also gives T and thus u by shifting one
place back. Either reading gives Q as \(I\lor u\) and W
as \(I\lor T\). Both therefore give the same anchor list
of Q positions and the same I, u, T, W and N fields.

### Let C omit the first tick

In plain C group runs across single zeros. Each group
corresponds to one Q episode. Its final hit is one tick
before the drop. Its first hit is at birth for u one
and one tick later otherwise. These are the
[group rules](rank-flux-visible.md#moving-a-wait-into-the-preceding-empty-stretch)
before using any labels to locate the exact birth.
Truncate each anchor to the ticks from the first hit
through its drop. If Z counts the intervening ticks
before the true anchor then plain C gives

\[
               m'=m-1+u,\qquad Z'=Z+1-u .
\]

Use the [two anchor additions](rank-visible.md#recovering-the-history-of-the-site)
with this one-tick correction. Now index anchors by i.
If there are w intervening nonanchor episodes, each
has length one. Thus \(Z_i=w+\sum z_t\) over the
\(w+1\) gaps. Forward A gives \(G_i=Z_i+a_i\)
and reflected A gives \(K_i=Z_i+a_{i-1}\), by summing
R or J and adding w. The linear equation is

\[
        (G_i-u_i+u_{i+1})-K_{i+1}=Z'_i-Z'_{i+1}.
\]

Keep all shared fields above, including the intervening
lists of N and the interior empty lengths \(z_2,\ldots,z_w\)
on the two A readings. Also keep
\(G_i+b_i=Z'_i+m'_i\) on the forward and C readings.
With canceling coordinates these are ordinary applications
of the [addition theorem](additive-history.md).
Integrating the differences from one true initial value
uses only the distinct \(Z'\) symbols of the C grammar.
We obtain Z, m, G and hence a and b at each anchor.

The other addition is unchanged.

\[
       z_1[w>0]+\sum_{t=2}^{w+1} z_t=(Z_i-w)[w>0].
\]

The two summands come from the forward and reflected
readings respectively. Retain the same shared fields
and the G and K values shared with the first result.
This determines every gap. Expand the intervening lists
using slices of the original forward run grammar. Each
such list is specified by its gaps and the shared fields,
since nonanchors have \(a=0,b=1\). This gives the forward
summary. Reverse and shift the gaps and counts for the
other summary. If there are no anchors all surviving
episodes are units and the direct reading already works.

For the bare X expansion use binary doubling for each
empty stretch and the two occupied pieces. A remaining
episode is silent exactly when Q and W are both zero.
Its large ordinary birth mark is \(W[a=0]\). This
proves the claim. In particular every omitted 2 can be
restored on the **bare** mask by testing \(a>0,I=0\).

## Retaining the wait locations

Another version keeps label 4 at the first occupied tick
of a silent wait, as in [the original proof](rank-flux-visible.md).
Do not delete the episode. Instead use the same shortening
as there, with \(\ell=a\) on a silent episode and zero on
a visible one. Replace z by \(\hat z=z+\ell\) and a by
\(d=a-\ell\). This leaves R unchanged. On the reflected
side use \(J_i=d_i+\hat z_{i+1}\), obtained by subtracting
\(\ell_i\) and adding \(\ell_{i+1}\) to the observed gap.
Both readings know the \(\ell\) lists, so retain them as
common fields in place of N. The anchor argument is
unchanged. Restoring the occupied wait ticks from the
lengths now gives the original mask with all its 2s.

## Using the labeled right neighbor instead of u

Suppose we still omit label 2 at \(b>1\), but have no
u annotation on I. Suppose the right mask C carries its
full first-hit labels, or the equivalent labels with 4
at the start of the wait. In either version above we
can restore the dropped 2s on the shortened list. With
wait locations we can expand to the full marked word.

The labeled C locates every Q interval exactly, including
its length, u and I. With no I, the reversed A reading
knows all Q positions because \(Q_i=W_{i-1}\), and
the two anchor additions apply with the true m and Z.

Otherwise adapt the [three layers](rank-multiple.md#three-equations)
on records beginning just after an I and ending with the
next I. Use d for a, with \(d=a\) in the bare version.
The positions in a record are \(1,\ldots,l\) with the
preceding I numbered zero.

* Forward A knows all Q positions. Reflected A knows
  every Q position except possibly 1. Indeed l is an
  anchor, and at \(1<t<l\) we have \(Q_t=W_{t-1}\).
  Both readings know the common list of Q positions
  omitting 1 whenever \(l>1\). The first layer uses this
  list, l and the endpoint distances as before. It
  recovers the missing membership from the C list size,
  and also \(m_l\) from the telescoping differences.
* In layer two, whenever \(l>1\), put position 1 at the
  left of the common list **unconditionally**. Number
  all slots from the right. For every position t on
  this extended list the two A summands are
  \[
      b_t-b_l-\sum_{v=t+1}^l R_v,\qquad
      \sum_{v=t+1}^l J_{v-1}.
  \]
  They sum to \(m_t-m_l\). C supplies \(m_l-m_t\)
  on its actual Q list, padded by zeros. Thus the
  joint sum is zero except at the extra leftmost slot
  when 1 is absent from Q. There it is \(1-m_l\),
  known after layer one. This handles a positive
  \(d_1\) even though its selection bit was erased.
* With all m recovered, the third layer gives the
  entire J list from
  \(R_t+b_t-b_{t-1}-J_{t-1}=m_t-m_{t-1}\).
  Between successive anchors subtract the intervening
  m values from the distance to obtain the sum of the
  gaps. Every gap except the first equals the preceding
  J since the intermediate episodes have d zero.
  Subtraction gives the remaining gap and then d for
  all episodes through \(l-1\).

These are [successive additions](additive-layers.md)
with the same three separate inputs. Adjoin the next
record for the final d. The resulting record names now
specify all b, R and I values and the restored sole
labels. Carry the shared wait lengths or counts through
the layers. Use a forward grammar slice for each named
record. To fill the labels on longer runs within a long
record, the following observation is needed in addition
to the list names.

### Expanding within one record

On a fixed record the three input lists themselves have
small grammars, by slicing. In particular C gives the
actual m list of all Q positions there. The reflected
reading knows the Q slots after fixing just the one
missing membership bit for this record. The two anchor
additions now work **inside this record** on its Q
positions. At the ends supply the two adjacent anchors
as context, including their true initial values. Equivalently
use \(G_i-K_{i+1}=Z_i-Z_{i+1}\) on all but the last
anchor and append the last G and Z separately. The
second addition recovers the gaps with the same shared
fields as above. This gives a small grammar for every
restored piece, and there are only polynomially many
piece names. Thus the expansion requires no assumption
that an arbitrary named vector expands cheaply.

## Bounded runs of sites

Fix an integer \(k\ge1\). At one residue class of sites
modulo k retain the 2s on longer runs or supply the extra
u bit on I. At the other sites erase those 2s and supply
no u. Keep 4 at wait births throughout. Use the plain C
version at the chosen sites if needed, and work to the
left from these sites and the right exterior. At most k
successive polynomial bounds suffice. Thus the [all-width
counter](rank-flux-visible.md#the-bound) takes polynomial
work in n, the largest remaining individual ratio and the
same retained gap parameter as before. The exponent can
depend on k. This gives no uniform bound for arbitrarily
long chains of sites.

Where full 2s are retained one can put 4 on first hits
instead. The site immediately to the left can use those
labels directly. After restoring all first-hit labels
apply the [wait reconstruction](rank-flux-waits.md).
The bare summary claim alone does not justify reinserting
the deleted 4s at their original offsets.

## Checks

The [independent checker](rank-flux-sole.py) tests both
methods, with waits shortened or removed, on the packed
laps through width 36. At 35 there were 91,848 sole
labels, 41,577 with \(b=1\) and only 2,333 of those
outside the short-gap rule. Transfer propagation leaves
594 such labels. It requests u at 100,849 of 199,723
episodes with multiple visible discharges, with 20,209
ones. In the shortened version, position 1 in a record of length
greater than one had positive d in 6,084 cases and was
missing from Q in 56,362 cases. These frequencies do
not bound the factor ratios.

    python3 rank-flux-sole.py
