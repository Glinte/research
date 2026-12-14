# One marked edge per site suffices at every width

One can bound the [all-width counter](rank-flux-visible.md)
using only individual collision words with first hits
labelled. There is **no additional gap parameter** in this
version. It uses an extra bit at visible runs that discharge
more than once. We can omit a different label everywhere,
including at odd widths with arbitrarily long silent waits.
The [later reconstruction](rank-flux-tokens.md) also
allows **every 4 to be changed back to 1**.

## What to measure

Use inverse time from the packed root through the tick before
its return. At a receiving site j write L, S and U for the
left, central and right occupancy bits, with missing neighbors
empty. Take \(A=LS\). Each positive run of S begins with a
ticks without L followed by b ticks with L, giving a run of
b ones in A. A discharge is an occupied tick with U zero.
Write u for U at the start of the episode. A silent run
starts with a unit pile and u zero. All others are visible.

Mark just the first hit of each A run as follows. Leave all
unlisted letters unchanged.

| Label | Condition |
|---|---|
| 2 | Visible sole discharge with \(a>0,\ b=1\) |
| 3 | Visible multiple discharges with \(u=0\) |
| 4 | Silent with \(a>0\) |
| 5 | Visible multiple discharges with \(u=1\) |

Take B to be the maximum of one and the number of different
nonwrapping length-k factors divided by k over these words
at all sites and positive k.

**Theorem.** From n alone the counter FluxVisible in
[rank_visible.py](rank_visible.py) computes the first packed
return, midpoint bit and physical pulse count in deterministic
\(\operatorname{poly}(n,B)\) bit work. The
[short-gap rules](rank-flux-sole.md#a-short-gap-rule) may
be used to reduce the labels. Whether B grows
subexponentially remains open.

The earlier [first-hit criterion](rank-flux-waits.md) also
allows a gap scanner to certify complicated pairs cheaply.
The present criterion pays for the 3 versus 5 distinction
even when the scanner can handle that situation directly.

## Why this covers the gap test

Call grammars of size polynomial in n and B small. The
[phrase bound](local-history.md#4-bounding-the-number-of-phrases)
gives small grammars for our individual inputs. The following
is a size argument on genuine packed laps. The counter
checks predictions without knowing these words.

On **all** runs, before deleting waits, we can read u.
It is given at multiple discharges. At other runs it is
one exactly for a 2 or \(b>1\). Indeed a silent pile has
\(b=1\) and a sole discharge has U present on every tick
before the last. Write I for membership in labels 3 or 5.
The positive transfer bit T at the drop equals the next u,
by persistence through empty ticks. Visibility is exactly
\[
                            I\lor u\lor T .
\]
This follows because a sole discharge without right support
at either end is a one-tick unit pile. The root has all
receiving sites empty, so the first u and the last T are
zero. By filtering the run list we obtain the
[retained gap pair](rank-multiple-gaps.md) jointly. Its full
factor ratio is polynomial in n and B.

It remains to restore the missing 2s on \(b>1\) together
with the positions of the 4s in the original collision word.
Recovering those 2s after deleting the waits would be
insufficient. A grammar for the unmarked intervals inside
one set of gaps need not synchronize with another grammar
on the same list.

## The same partition from three readings

Fix \(j\ge2\), since L is constant at site one. Call
\(j-1\) the sender and j the receiver. Use the
[bare summaries](rank-flux-sole.md#the-bare-summaries)
at these two sites. They delete whole runs labelled 4,
adding their durations to the intervening empty time.
They know the number of deletions per gap. At a site with
only such runs there are no longer runs to restore. A
sender of an actual collision cannot have only deletions.

First group the runs of A across **single zeros**. Use
cyclic gaps. Each group corresponds to a sender episode
of duration \(M>1\) on the bare list. These are precisely
the sender episodes with hits on the right, by the
[interval rule](rank-flux-waits.md#delete-whole-waits-at-the-sender).
Let Z count the ticks strictly between the preceding
such episode and this one. If there are r A runs in this
group and the initial right support of the sender is v,
then
\[
  M=\sum b+r+1-v,\qquad
  M+Z=\sum (R+b),\qquad R=z+a .
\]
Here z is the original empty length before a receiver
episode and R the preceding A gap. The first equation
counts hits and discharges. The second uses distances
between consecutive group endpoints, each one tick before
the corresponding sender drop. Also v is the bit
\([a>0]\) at the first receiver run of the group, and
all other runs have a zero.

Mark a receiver run as short when \(b=1,\ a>0\),
equivalently when it has length one and label above 1.
A group **ends with a short run exactly when \(M=2\)**.
In that case there is only one run, v is one and its
length is one. Conversely a short run must start its group,
so if it also ends it the first equation gives two.

Make a block out of a possibly empty chain of groups with
\(M=2\) followed by one with \(M>2\). If none has \(M>2\)
there is nothing to restore. Each of the following three
readings can find the blocks independently.

1. The original marked A detects groups by R and cuts after
   groups whose final run is not short.
2. The sender's bare summary gives M and Z on the sender
   list, counting intervening unit episodes in Z.
3. In the receiver's bare summary reinsert one placeholder
   **per deleted run** using the counts. Such a run is
   short and has a positive a. No block can begin immediately
   after it. At a placeholder the incoming R is greater than
   one. At all other potential starts the previous run also
   survives, so the bare R is exact. Consequently the rule
   for a block start, \(R>1\) with predecessor not short,
   is available throughout. The summary knows b, I, the
   first-hit labels and positivity of a on the expanded list.
   It need never split a gap containing deleted time.

This is why the extra grouping matters. In the third
reading a gap immediately after a placeholder need not
reveal whether two A runs are in the same group.

## Attaching the erased labels

On each block use the two fields

* P, the list of distances \(M+Z\), one per group,
* K, the ordered list of b values with first-hit labels
  from the input, one per A run.

The central reading supplies \((P,K)\), the sender gives
P with the M list, and the receiver gives K with all
restored 2s. Each list may have a long expansion. The
[grammar operations on lists](rank-multiple.md#three-readings)
give only polynomially many distinct names and handle
the cyclic seam separately.

Given P and K, the number of groups fixes the partition
inside a block. All but the last consume a single run.
The M list gives v in each group by the first equation.
This locates every missing 2. Thus either auxiliary
reading with P and K determines the same answer. The
[three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
gives a small grammar of P, K and the restored labels jointly.

To expand, recover R on the first run of each group by
subtracting the sum of b and \(r-1\) from its distance.
The other R values equal one. This describes the tick
piece completely, including all 4s. Only the final group
of a block can need a new 2 and only at its first hit.
Take an original grammar slice for that piece and edit
this one position. There are polynomially many piece
names. Rotate to the packed root and change 5 back to 3.
We now have all the first-hit words required by the
[wait reconstruction](rank-flux-waits.md), proving the
theorem together with the gap bound.

## Checks

The [independent partition checker](rank-flux-blocks.py)
uses only the reduced inputs for the three readings.
It compares their partitions, both common fields and the
restored labels against literal packed sweeps through
width 36. At 35 there were 410,920 blocks with as many
as 973 groups per block. It restored 50,271 missing 2s.

    python3 rank-flux-blocks.py
