# Erasing excursions of individual ranks

Fix a receiving site i on the inverse packed lap of width n.
An excursion of rank r across i is a maximal interval with
\(P_i<r\), where \(P_i\) is the mass strictly before i.
Throughout this interval the particle of rank r in left-to-right
order is at or to the right of i. The packed root splits all
such intervals.

**Erasure rule.** Keep an excursion exactly when it includes
a row with site i empty. If Q is the adjusted mass from the
[collision tail theorem](rank-birth-tail.md), then
\[
 [Q_i(t)<r]=[\text{rank r is in a kept excursion across i at t}].
                                                               \tag{1}
\]
The closing transitions of the kept excursions are precisely
the marked bits \(W_i\), one rank per mark. In particular
\(Q_i\ge i+1\), since rank \(i+1\) never gets beyond i.
Reaching a site farther right does not suffice. At width 12,
the excursion of rank 12 across site 8 on rows 8 through 26
reaches site 11, yet site 8 stays occupied throughout.

There is freedom to keep *more* excursions. The choices below
preserve the strip prediction even when made independently at
every episode. At one extreme the new binary observation is
just the support of **three consecutive sites**.

## Picking an erasure depth

Suppress i. Take a birth on transition t of size H, with a
initial occupied ticks before the first left collision, then b
consecutive collisions through the drop at \(e=t+a+b\).
Write \(p=P(t)\) and \(v=p-H\). Every new excursion here is
of rank \(v+j\), for \(1\le j\le H\). Those returning before
the first vacant row are exactly
\[
     [t+1,t+a+j],\qquad 1\le j\le \min(H,b).                   \tag{2}
\]
Indeed P falls to v and rises by one at each collision.
A rank still across the cut after the drop witnesses a vacancy.
This exhausts the excursions since P can fall only at a birth.

Choose any integer \(1\le s\le\min(H,b)\) at each episode.
Erase the first s intervals in (2), those of smallest ranks.
The resulting threshold tests are still nested in rank.
On the occupied rows of this episode take
\[
 Q^s=\max(P,v+s),\qquad W^s=[\text{one of the last }b-s
                   \text{ collisions}],\qquad R^s=Q^s+W^s .
\]
On empty rows use \(Q^s=R^s=P,\ W^s=0\). These thresholds
perform exactly the stated erasures, even for ranks already
across the cut at t. Taking \(s=\min(H,b)\) gives the original
Q and proves (1). The [paths at adjacent sites](rank-birth-weight.md)
follow those retained returns further to the right.

## Reflection of the choices

On the packed lap write \(s^*\) for the choices obtained by
giving the reflected partner of every episode its original s.
Then for every rank r
\[
             [Q^s(u)<r]=[Q^{s^*}(-u-n+r)<r].                  \tag{3}
\]
Indeed the raw thresholds satisfy
[rank reflection](rank-clock-waves.md#one-comparison).
The [partner episode](rank-birth-positive.md#reflecting-an-episode)
has parameters \((b,a,H)\) and opens at
\(t^*=-t-n+v-1-a\), with the same low mass v. For the last
assertion one can use the clock \(z(t)=t+n-P(t)\).
The last collision of the partner is at \(-z(t)-1\), and
applying this rule twice gives \(z(t^*)=-e-1\).
Thus its opening mass is \(v+b\). At rank \(r=v+j\) the
reflection of the interval in (2) is precisely
\([t^*+1,t^*+a+j]\). This pairs up the erased intervals.

Put \(w(t)=t+n-Q^s(t)\) and write \(\bar W^{s^*}(u)=W^{s^*}(-1-u)\).
If D is \(H-s\) at each birth and zero otherwise, then
\[
 \Delta Q^s(t)=W^s(t)-D(t),\qquad
 D(t)=(1-W^s(t))\,\ell_{\bar W^{s^*}}(w(t)),                  \tag{4}
\]
where \(\ell\) counts consecutive ones beginning at the given
index. Each birth with \(H>s\) supplies one whole run in the
reflected word starting at \(w(t)=z(t)\), of length \(H-s\).
The clock skips all further ones in that run. Earlier visits
to its initial level have \(W^s=1\). This proves (4) by the
same scan as for the original clock.

Consequently the two words \(W^s,\bar W^{s^*}\) in parallel
and the single word \(Q^s\) have cyclic factor scores within
a polynomial in n of one another. In one direction use (4)
with one initial mass and n extra ticks. In the other direction
positive increments give \(W^s\), and (3) recovers the dual
mass at reflected times by n threshold tests with a margin of
\(n+1\) ticks. These bounds hold simultaneously for a fixed
number of sites, with one initial mass per site.

## The same seven sites suffice

The [seven-site prediction](rank-birth-tail.md#the-seven-site-prediction)
and its strip bound hold with \(W^s,\bar W^{s^*}\) in place
of the original pair. Indeed, writing \(Y=R^s-P\),
\[
 \Delta R^s(t)=W^s(t+1)-D(t).
\]
At birth Y starts at s. It waits, decrements on hits down
to one, then holds at one until dropping to zero. Check the
four change rules used in that prediction.

* A fall is a birth subtracting the specified magnitude from
  H. It needs a transfer of at least two. A drop is from one.
* A rise is a collision from one to one with the right neighbor
  occupied. This uses \(s\ge1\).
* During collisions the count is their remaining duration
  minus the remaining rises. Given the count and future
  increments we can follow it until the drop. The duration
  is at most n, and the next site collides for that duration
  less one before being absent.
* For equal counts with a staggered start of collisions, a
  first rise before the earlier drop would require the other
  copy to have reached one too, although it has taken fewer
  collisions. A rise before a delayed birth is impossible.

The unchanged update with \(x_i=R^s_{i+1}-R^s_i+Y_i-Y_{i+1}\)
and these rules are all the comparison uses. In particular
it compares *increments* at births and during collisions.
It never requires that an episode with a fall have no later
rise. Thus initial R and Y on the seven sites and the
increments of R on \(K+n+1\) ticks suffice, and (4) gives the same
\(k+2n+2\) observation length for a k-tick strip.

One may minimize the strip score over all depth assignments.
If \(s=s^*\) the [binary XOR test](rank-birth-xor.md)
also applies, using one directed lag at either parity.
Even widths can omit the lag if \(s\equiv b\pmod 2\) on
every episode, since the retained tails then have even length.
These choices can depend on the entire lap. The
[period algorithm](local-history.md) needs none of them.

## The shallowest erasure gives ordinary triples

Take \(s=1\) everywhere. Then
\[
 R^1_i=P_i+[x_i>0],\qquad
 W^1_i(t+1)=[x_{i-1}(t),x_i(t),x_{i+1}(t)>0].
\]
The right side means that all three piles are positive.
A collision is followed by another collision exactly when
the right neighbor is occupied. No pile sizes or earlier
history enter the mask. The [four-cut prediction](rank-triple-predict.md)
reduces seven cuts to four here and to two at even widths.

Here the adjusted thresholds themselves describe a row of
particles. Indeed \(P_i\le Q^1_i\le P_{i+1}\), since the
erasure adds at most one, only at an occupied site. At each
site move its first particle one step to the left exactly
when occupied and \(W^1_i=0\), leaving the head alone.
This gives prefix masses \(Q^1_i\), with exterior masses
zero and n. The new ranks still move by at most one site
per tick. In fact
\[
                Q^1_{i-1}(t)\le Q^1_i(t+1)\le Q^1_{i+1}(t).
\]
A fall needs a birth and leaves \(P_{i-1}(t)+2\). A rise
leaves \(P_i(t)+1\le P_{i+1}(t)\). For the remaining
inequalities use spatial monotonicity. At least two particles
stay at the head for \(n\ge2\) by (1) at rank two, where
the only possible erasure already occurs at depth one.

The [implementation](rank_birth_excursions.py) returns both
clocks' readings. The [checks](test_rank_birth_excursions.py)
compare the deepest erasure with a scan of all rank excursions
through width 24. They verify (3) and (4) with asymmetric
choices through width 22 and pool three assignments in
seven-site comparisons through width 20.

    python3 -m pytest -q test_rank_birth_excursions.py
