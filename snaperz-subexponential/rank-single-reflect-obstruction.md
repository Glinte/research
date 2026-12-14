# A local obstruction to aligning the two episode words

Can one remove the extra word \((a,I)\) from the
[even-width criterion](rank-single-reflect-even.md) just by
combining the one-site identities and reflection?

**No for these local constraints.** There are cyclic columns
passing the [one-column gap transfer](gap-transfer.md#all-choices-on-one-block)
with both normalized contacts, with the right and left parity
rules and with the reflected discharge identities. Each of the
following words has a binary grammar of size \(O(k)\).

* Each individual collision mask B or C.
* Each individual prefix increment word incident to the column.
* The episode word \((z,e,u)\).

But both the episode word \((a,I)\) and the paired masks \((B,C)\)
have factor ratio \(\Omega(2^k)\). This holds even with positive
episodes of length exactly 13, with just one or two discharges
each. Here k is a parameter of the construction. These columns
are **not packed laps**. In particular the empty site always
has both neighbors occupied. No conclusion on the growth of
the packed criteria follows without studying further columns
or the boundary conditions.

## Two periods

Take \(p=2^k+1,\ q=p+2,\ N=pq\) for \(k\ge1\). These odd
periods p and q are coprime. Use N episodes in order indexed from
\(-(N-1)/2\) to \((N-1)/2\), so reversal negates the index.
For episode i set
\[
 a=5+4[p\mid i],\qquad h=b=13-a,\qquad
 I=e=[q\mid i],\qquad z=u=1.
\]
Write one empty tick followed by 13 positive ticks numbered 0
through 12. The empty tick receives h from the left. During the
episode the left support L is absent on the first a ticks and
present on the last b. The right support U is one except on
tick 12 and, if \(I=1\), also on tick \(f=(a-1)/2\).
Both neighbors are positive on the empty tick.

Start the central pile at h, updating a positive x by
\(x'=1-L+xU\). Until tick a it grows by one except that
a discharge resets it to one. The early discharge, if any, has
positive transfer because \(h\ge4\). Tick a starts with pile
13 if there was no reset, or \(1+f\) after a reset. All
subsequent C ones leave it unchanged. The drop on tick 12
sends a positive transfer and empties the site. Thus U is
always positive just after any discharge, and stays positive
through the empty tick.

Call even-numbered positive ticks right ticks of this site.
On them the pile is positive even when \(L=0\) and odd when
\(L=1\), since f is even and a odd. Odd-numbered ticks have
a positive odd pile and \(U=1\). The empty tick is a left tick.
These are the [one-site alternating rules](support-alphabet.md#two-ticks-at-even-width).

## Contact and reflection

The incoming prefix increment on a block of 14 ticks is
\[
                         (-h)\ 0^a\ 1^b .
\]
The marks for the gap transfer are either empty or the single
interior position f. The outgoing increment is zero on the
empty tick and \(1-x(1-U)\) on the other ticks. Normalize the
incoming profile to 8 at each empty tick. This is consistent
as \(b=h\), and its minimum is zero in any episode with \(h=8\).
The outgoing profile equals the incoming profile plus the pile
size minus one. It is 7 on the empty tick and nonnegative
throughout. It reaches zero just after the early discharge in
any episode with \(h=8,\ I=1\). Such an episode occurs at
\(i=q\). The outgoing profile is at most 19 because there are
at most twelve positive increments in a block. Thus both
contacts hold with uniformly bounded profiles.

In the notation of the [reflected lists](idle-history.md#reflection-supplies-the-transfer-amounts),
a sole discharge has gain count a and both its gap and transfer
amount equal to 12. In a double episode both gain counts equal
f. The two gap lengths are \(f,\ f+b-1\), and the transferred
amounts are \(f+h-1,\ f\). Since \(h=b\) and the episode types
match at \(i,-i\), reversing the discharge list and exchanging
fresh and drop flags gives exactly the reflected data. Also
the gain word on B zeros has the required reflection. Within
each block it is a zero followed by a palindrome of a bits,
and the block types agree in reverse order.

## Size separation

A block of B and a block of the incoming increment depend only
on divisibility by p. The triple \((z,e,u)\) depends only on
divisibility by q. The outgoing increment and C blocks are
constant on sole episodes, and on double episodes have just
one exception to the usual \(a=5\) case, at \(i=0\). These are
periodic words with at most one exceptional block, hence have
\(O(\log N)\)-size grammars by binary doubling and cutting at
the ends.

Each ordinary length-q factor of the episode pairs \((a,I)\)
reveals its starting phase modulo p and modulo q, since it
contains at least one mark of each kind. Thus all \(N-q+1\)
starts give different factors. In \((B,C)\) take factors of
length \(14q\) beginning on the corresponding empty ticks.
They recover every a by the final B length and every I by
whether there is a second C zero inside the positive episode.
This proves both lower bounds.

The [check](rank-single-reflect-obstruction.py) uses the existing
gap transfer's allowed outgoing blocks, checks both normalized
profiles and the reflection, and counts the indicated factors
for \(1\le k\le5\).

    python3 rank-single-reflect-obstruction.py
