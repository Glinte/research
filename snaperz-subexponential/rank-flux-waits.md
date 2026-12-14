# Putting the silent wait mark on the first collision

The [all-width counter](rank-flux-visible.md) can charge all
its individual marks to **first hits of collision runs**.
In particular it need not charge where in a long string
of zeros a silent particle arrived.

Use inverse time from the packed root through the tick before
its first return. Write S for occupancy at a receiving site j,
L and U for its left and right neighbors, with exterior zeros.
An episode is a positive run of S. It consists of a ticks with
L absent and then b ticks with L present, making one full run
of \(A=LS\). It starts with pile h after z empty ticks,
cyclically. A discharge is an episode tick with U absent.
The last discharge is the drop.

On A give every first hit one of the following labels.

| Label | Condition |
|---|---|
| 1 | \(a=0\) |
| 2 | \(a>0\), visible, one discharge |
| 3 | \(a>0\), visible, multiple discharges |
| 4 | \(a>0\), silent |

Leave all other hits at 1 and zeros at 0. Silence means
a unit pile facing an empty right neighbor at birth.
It waits at one with U absent through its drop, so \(b=h=1\).

**Theorem.** Let B be the largest factor ratio of these
individual words and E the [earlier ratio](rank-flux-visible.md#the-bound)
with 4 at the first occupied tick. Each is polynomial in n
and the other. Thus the counter takes deterministic
\(\operatorname{poly}(n,B,D)\) bit work from n alone, with D
the same retained gap parameter as before. No general
subexponential growth bound is known.

Moving 4 forward to the next hit takes a two-state scan.
The other direction is harder. A sender can go through
several episodes between hits on its right edge. We will
find the **last empty stretch** of that sender even when
the two incident records are compressed separately.

## Delete whole waits at the sender

Fix \(j\ge2\). At site one a is always zero. Call \(j-1\)
the sender. Its right collision word is A. Call grammars of
size polynomial in n and B small. Use the usual
[factor and phrase bounds](local-history.md#4-bounding-the-number-of-phrases)
and [grammar operations on lists](rank-multiple.md#three-readings).
We can work cyclically and rotate each answer back to the
root. One copy of any particular interval can be extracted
as a grammar slice.

First produce two small summaries of the sender on a common
list. Delete all its episodes labelled 4, counting their
**whole duration** as part of the surrounding empty stretch.
To get this incoming collision word, just turn every 4 into
a zero. The sender's right collisions are unchanged. Retain
the labels of A at the receiver, including its 4s.

On remaining sender episodes use letters
\[
  (z_s,a_s,b_s,Q,W,I),\qquad
  Q=[a_s+b_s>1],\quad W=[a_s+h_s>1],
\]
where \(z_s\) includes deleted time and I denotes a visible
multiple discharge. This is the **forward summary**. A
second **reflected summary** has \(h_s\) in place of
\(b_s\). Each summary is small separately.

Here is why the [three-layer reconstruction](rank-flux-visible.md#recovering-the-information-needed-at-births)
applies to the shortened list.

* Deletion preserves reflection. Deleted runs have the same
  duration in both orientations, so the new empty lengths
  still reverse. The reflected summary reads the preceding
  empty length from the neighboring record, and swaps Q and W.
* Every remaining episode with I zero still starts with
  right support Q and sets the next initial right support
  to W. Across a deleted episode the right support is zero
  throughout. Thus deleting any number preserves persistence
  to the next retained birth.
* Every Q interval stays at its original ticks. It contains
  at least one A hit. In A, group runs across **single zeros**.
  Each such group is one Q interval, from the first hit or
  one tick earlier through one tick after the last hit.
  Its initial right support u is one exactly when the first
  hit has label above 1. This is precisely the
  [right reading](rank-flux-visible.md#moving-a-wait-into-the-preceding-empty-stretch)
  with the wait test moved onto the hit.

The three readings therefore give the summary by the same
layers and [two final additions](rank-flux-visible.md#restoring-the-tick-tape),
with zero residual wait lengths. They keep I as a shared
field. In particular we do not need a summary containing
both \(b_s\) and \(h_s\). This construction uses the
first-hit words directly at each site, with no iteration
of the polynomial over the width.

## What the sender can supply

On the sender's Q list let Z count the ticks strictly between
the preceding Q episode and the current one. Both summaries
give Z. Count the \(z_s\) stretches and one tick for each
remaining non-Q episode in between. Write M for the current
Q duration in forward time. The forward summary gives M.
The reflected one gives the sender's initial pile H.

Number receiver episodes in order. Let \(R_i=z_i+a_i\)
be the zero length before the i-th A run. A Q group starts
precisely at \(R_i>1\). There is a drop after the preceding
group's last hit, Z ticks in the gap, and one more tick
before the first hit if \(u=0\). Thus
\[
             R_i=Z+2-u,\qquad u=[a_i>0].
\]
The remaining runs in the group have \(R=1,\ a=0\).

Put \(F_i=u(R_i-1)=uZ\) at each group start. **Both sender
summaries separately supply \(K_i=F_i-a_i\)** even though
they need not see u. Indeed if \(u=1\), the receiver was
born just after the preceding sender drop and waited through
the final empty stretch before this Q. The previous sender
episode cannot have been deleted, as it sent a positive
amount. Hence \(a_i=z_s\). If the two Qs are consecutive
in the shortened list then \(K_i=0\) for either u, even
if some silent waits were deleted between them. Otherwise
the last intervening episode has Q zero, hence I zero.
Its W gives u. Output \(Z-z_s\) when W is one, zero otherwise.
This also covers the gap through the root.

## A partition all readings recognize

The reflected receiver reading gives \(J_i=a_i+z_{i+1}\)
and \(h_i\) in place of \(R_i,b_i\), with the same labels
in corresponding order. It may miss whether \(R_i=1\)
when \(a_{i-1}>0\) and \(a_i=0\). Resolve this by retaining
a start exactly when
\[
          a_i>0\quad\text{or}\quad
          (a_i=a_{i-1}=0\ \text{and}\ R_i>1).
\]
In the second case \(J_{i-1}=R_i\). Both receiver readings
know this partition.

A discarded group starts with u zero and follows a group
whose last A run had positive a. Such a previous group must
consist of a single run with u one. Equivalently its Q has
I zero. Conversely when the previous Q has I zero it has
just that form, and the sender knows the current u from W
of the immediately preceding remaining episode. Thus both
sender readings merge exactly the discarded groups into
their predecessors. There are no two consecutive discards
because a discarded Q has u zero and I one.

Use one record per retained start. Let i and j' be successive
starts, with \(\lambda=j'-i\) using lifted cyclic indices.
A record contains runs i through \(j'-1\). Its receiver
readings know \(\lambda\), u and the first label, all later
labels being 1. Its forward receiver and both sender readings
agree on the merge flag and the gap of any merged group.
Among the internal R entries all are one except that a merge
gives \(R_{i+1}=Z_{\rm merged}+2\). The forward receiver
reading knows Z at each group from \(R_i,u\), knows I from
the number of discharges, and knows M by measuring the Q
interval.

## Two additions recover the whole marked word

We will apply the [addition theorem](additive-history.md)
twice to the same partition. Both applications use the two
receiver readings. One uses the forward sender and the
other the reflected sender as the third reading. A shared
field can be retained by adding opposite coordinates on
the two inputs that know it. Lists can be given names
since each grammar join completes at most one new list.
Only the specified projections of an input survive an
addition.

### Common part

Use the following three terms.
\[
 \left(\sum_{t=i+1}^{j'}R_t-F_{j'}+F_i\right)
       -\sum_{t=i}^{j'-1}J_t
       +(K_{j'}-K_i)=0 .
\]
This follows from \(R_{t+1}-J_t=a_{t+1}-a_t\) and
\(a_i=F_i-K_i\) at retained starts. In both applications
keep the common fields above, including the Z values,
I flags and merge data. Retain the **interior b list**
\(b_{i+1},\ldots,b_{j'-2}\) as a shared field of the
two receiver inputs. For every such t we have \(a_t=0\)
and \(R_{t+1}=1\), hence \(h_{t+1}=b_t\) by the
[unit-gap rule](gap-transfer.md#restrictions-from-the-preceding-cell).
The list is empty for \(\lambda\le2\). For \(u=0\)
and \(\lambda>1\) keep \(b_i=h_{i+1}\) the same way.

We obtain \(F_i=uZ\). Integrate the K differences from
one true initial K by a scan. The number of distinct K
values is at most the number of sender grammar letters
on this partition. Thus \(a_i=F_i-K_i\) is now known.
Every internal a is zero.

### Additional fields

With the forward sender keep the M of each Q in the
record as a common field with the forward receiver.

With the reflected sender instead use another coordinate.
The forward receiver contributes
\[
                        X=[u=1,\ I=1]\,b_i .
\]
The reflected receiver supplies Y, equal to \(h_{i+u}\)
if \(\lambda>u\), and zero otherwise. The reflected
sender knows H and, for a merge, the initial pile
\(H'\) of the appended Q. Use
\[
                     Y=X+I(H-1)+[\text{merge}](H'-1).
\]
Here I belongs to the first Q. There are four cases.

* With u zero, the first sender tick discharges, giving
  \(h_i=H-1\).
* With u one and I one, the sender gains throughout the
  first A run before discharging into the next receiver
  episode. Hence \(h_{i+1}=H-1+b_i\).
* With u one and I zero, a merge gives
  \(h_{i+1}=H'-1\) from the appended Q's first tick.
* Without a merge in that last case \(\lambda=1\),
  so both sides are zero.

The first addition gives the common part with M, the
second gives it with X. The original forward receiver
supplies M and X together. The
[three-pair consequence of addition](rank-gap-odd.md#synchronizing-the-lengths)
therefore gives all these fields jointly in a small grammar.

For a Q with r A runs,
\[
                     M=\sum b+r+1-u ,
\]
counting its hits and discharges. In an unmerged record
this gives the last b by subtraction. For more than one
run the first b comes from X if u is one and from the
shared unit-gap field otherwise. In a merged record the
first Q has just one run with \(b_i=M-1\), and the
duration of the appended Q gives the final b.

We now know all R and b values, the labels and every a
within each record. Take an original grammar slice for
the corresponding A piece starting with its preceding
zeros. There is at most one 4 in the piece, at its first
hit. Move it back by the recovered \(a_i\), changing that
hit to 1. This stays within the piece since \(R_i>a_i\).
The number of different record names is polynomial, so
these slices and edits give a small grammar of the original
wait marking. This proves the claimed bound.

The record times, H and M need never be supplied to the
counter. Both additions are size bounds on genuine packed
histories used to limit the number of predictions.

## Checks

The [independent decoder](rank-flux-waits.py) erases the
wait locations, computes both partitions, checks the
separate sender readings and both addition identities,
and recovers every b list and the original markings. It
also compares each recovered start against the actual pile
trajectory. The checks pass on the packed laps through
width 36. At 35 the 492,999 records included 24,269
merges. Of 63,685 waits, 20,663 needed a positive correction K.

    python3 rank-flux-waits.py
