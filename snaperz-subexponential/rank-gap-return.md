# Two empty successors and the retained gap test

Use the [retained gaps](rank-multiple-gaps.md) on an even packed lap
in inverse time. At site j take consecutive visible episodes, allowing
silent singletons between them. The right side of the gap has a useful
**three-state observation**. On the first tick after a visible drop put
\[
 c=\begin{cases}
 0& x_{j+1}=x_{j+2}=0,\\
 1& x_{j+1}=0,\quad x_{j+2}>0,\\
 2& x_{j+1}>0.
 \end{cases}
\]
Use exterior zeros. Then \(T=[c=2]\). The observation is constant
through the next visible birth. With site j empty, site \(j+1\) keeps
its support, as does site \(j+2\) if \(j+1\) is empty. A silent
singleton has \(j+1\) empty and sends nothing there.

## A transition determined by the common key

For each visible episode let a count initial ticks without a left
hit, b count final hits, h be the birth pile and s the number of
discharges. Call it multiple when \(s>1\). Use minus and plus for
the incoming and outgoing gap states. On a multiple,

* \(a=1\) gives \(c_-=[b>2],\ c_+=[h>2]\).
* \(a=3\) gives the permutation
  \(0\to0,\ 1\to2,\ 2\to1\).
  The first case requires \([h=2]=[b=2]\).

In particular the permutation is independent of the two pile counts.
Both statements use just the common key K of the
[physical delays](rank-multiple-gaps.md#physical-delays-on-the-retained-list),
which includes a on multiples and always includes \(a+b,a+h\).

To prove the rules, let \(\gamma_i\) count the consecutive occupied
ticks of \(j+1\) within the episode just before discharge i. Write
\(q_s\) for the final amount sent. Both h and b are even, and a
is odd. The [amount equations](rank-visible.md#amounts) give
\[
            a=\sum_{i<s}(1+\gamma_i)+q_s.
\]
Here \(\gamma_1,q_s\) are even, and \(\gamma_i\) for \(2\le i\le s\)
are positive odd. Indeed the intervening right episodes have
continuous left hits, the first discharge comes on a right tick
of j, and the last pile is odd. Form the s positive odd numbers
\[
            r=(h-1+\gamma_1,\gamma_2,\ldots,\gamma_{s-1},b-1+q_s).
\]
Between discharges i and \(i+1\), site \(j+1\) has an ordinary
episode with birth pile \(r_i\) and length \(r_{i+1}\). The last
entry is \(\gamma_s\), since the last reset leaves one and each
further gain before the b hits adds one. Thus
\[
 \begin{array}{ll}
 c_-=2 &\text{if }\gamma_1>0,\qquad c_-=[r_2>1]\text{ otherwise},\\
 c_+=2 &\text{if }q_s>0,\qquad c_+=[r_{s-1}>1]\text{ otherwise}.
 \end{array}
\]
Indeed if the first discharge occurs at birth, its right episode
persists past one tick exactly when the second successor is positive
at that birth. For zero final transfer the last right episode sent
\(r_{s-1}-1\) to the second successor immediately before the final
drop. The same observation inside the list gives
\([r_i=1]=[r_{i+2}=1]\) wherever defined.

For a equal to one, s is two and \(\gamma_1=q_s=0\). For a equal
to three, either s is two with \((\gamma_1,q_s)=(0,2),(2,0)\),
or s is three with \((\gamma_1,\gamma_2,q_s)=(0,1,0)\). Substitution
gives the rules.

## Counting possible right words

Take any interval of complete groups from the delay test. Flatten K
to its visible records, one per episode. Let B count multiples with
\(a\ge5\). Let R count maximal **positive even** length runs of
multiples with \(a=3\) flanked immediately by

* a sole discharge with \(a+h=1\) on the left,
* a sole discharge with \(a+b=1\) on the right.

Use only runs and both flanks within the interval. For fixed K the
number of possible T words on the retained gaps is at most
\[
                             9\cdot 9^B 2^R .
\]
In particular this bounds the number of accepted delays on J,
with B and R computed on J. Different delays have different
shifted T words by the required least period on the middle interval.
The bound may be used for either physical delay count.

Pin the states at the two ends of the interval and on both sides
of the B multiples, at cost at most \(3^{2+2B}\).
Multiples with a one pin both states. A sole pins its incoming
state to two when \(a+b>1\), and to the set \(\{0,1\}\) otherwise.
The outgoing test is the same with \(a+h\), by the
[sole formulas](rank-multiple-gaps.md#why-the-other-gaps-are-local).
The T bits at these soles are therefore fixed. Along a remaining
run of multiples with a three, either pinned end determines all
states. Two unpinned ends require the two flanks above. State zero
then remains zero, while a start in state one ends in state one
only for even length. This proves the bound. The first incoming
gap can be treated as an interval end.

## Propagation through arbitrarily long episodes

A second constraint has no bound on a. If \(h=2\) and \(c_-=0\),
then \(b=2\) and \(c_+=0\). In fact the last three relevant piles,
starting at j, alternate
\[
                       (2,0,0),\ (1,1,0)
\]
during the initial absence. At the first left hit they are
\((1,1,0)\), then \((1,0,0)\), then all zero. Farther right piles
cannot affect this calculation. Conversely \(b=2,c_+=0\) force
\(h=2,c_-=0\). On a sole this is impossible because \(a+h=1\)
would give ordinary odd b. On a multiple the last two r entries
are one, so the distance-two rule makes all entries one.

Consequently any chain with \(h=b=2\) containing a multiple
with \(a=1\) has T zero on **every** intervening and adjoining
gap. Even at a single multiple with \(h=b=2\), if both T bits
vanish but the two successors are not both empty, s must be
odd and at least three, and \(a\ge5\). Indeed the first and
last r are one and the second exceeds one.

### Right obstruction for the eleven-column strips

The [open strips](rank-gap-strip.md#three-legal-pieces) already
fail to extend at the left. Independently, the prescribed right
side fails too. At relative site four, every piece has a multiple
\((a,h,b)=(1,2,2)\) born at tick 29. It forces state zero on
the following gap. The next episode starts at tick 35 with h two.
For type \(Y=0\) it has b four, impossible. For \(Y=1\) it has
b two, but the episode at tick 49 has h two and b four. Again
this is impossible. The argument only needs the piles and left
hits of site four and its discharge at tick 29.

Even allowing the last prescribed column to change, keeping the
piles and outgoing support of site three forces the indicated
births, h, a and b at site four. Thus any extension would have
to make the episode at tick 29 **sole**, and likewise all earlier
successive triples \((1,2,2)\) back to tick 5. This leaves open
different right continuations and gives no growth bound on the
general delay count.

The [checker](rank-gap-return.py) verifies the transitions on packed
laps through width 20 and reads the obstructing episodes in all
three pieces.

    python3 rank-gap-return.py

## An autonomous excursion at the mass of the gap

Let the two visible episodes flanking a retained gap have final
collision length \(b_-\) on the first and birth pile \(h_+\) on
the second. Number the first drop zero and the next birth \(Z+1\).
Write p for the mass through j on ticks 1 through \(Z+1\),
constant by the [gap rule](rank-visible-splice.md#the-exact-exchange).
Then
\[
                  p\ge j+\max(b_-,h_+),\qquad p\text{ even}.
\]
At the next birth the mass strictly before j is \(p-h_+\).
At the first birth it was \(p-b_-\). Both are even by the
[sector parity at selected births](rank-column-even.md#notation-and-results).

At tick zero keep the first p particles and pad to width p. This
keeps the first j sites, sets site j to one and empties all sites
farther right. It is a Catalan row in the same alternating sector.
Run ordinary isolated **inverse time** at this width, without inputs.

* Site \(i=j+1\) is positive at tick \(-1\), empty for exactly
  \(Z+2\) ticks and positive again at \(Z+2\), with arrival
  pile \(h_+-1\) and height \(p-j-h_+\).
* The first j sites and the support of j are exact through
  \(Z+1\). The interior visits of j in this excursion, excluding
  zero and \(Z+1\), are precisely the hidden singletons.

For the backward step to \(-1\) apply the ordinary forward sweep.
The carry reaching the gate between \(j-1\) and j is at least
two. Indeed on the actual row both sites were positive at
\(-1\) since \(b_-\ge2\), ruling out carries zero and one.
The isolated row has the same carry, so the one at j becomes two,
then sends one to i. This one stays at i for the rest of that
sweep. In inverse time the truncated j drops at zero and the
left side agrees. During the gap j is empty or a silent singleton.
It agrees with the isolated trajectory, since every singleton
sees an empty right neighbor. Thus the next birth also agrees.
One more isolated step gives the claimed arrival at i.

Consecutive such excursions with intermediate \(h=b=2\) splice
into **one** isolated width-p trajectory. From birth the isolated
suffix at j alternates \((2,0),(1,1)\) with trailing zeros, then
drains in two hits as above. The left side still sees exactly the
same support, and at the drop the isolated row is precisely the
next truncation. This gives a true Catalan realization of the
[adjusted prefix](rank-prefix-input.md) in this case. For
\(p=j+2\) it also gives the terminal word of that realization.
It has ones exactly at offsets \(1,3,\ldots,a\) from each such
birth between excursions. The narrower trajectory need not be
on the packed cycle.

### Two contacts and small gaps

Suppose \(h_+=b_-=p-j\). For \(Z\le11\), the only possibilities
are

| Z | Hidden visits relative to the first drop |
|---:|:---|
| 3, 7, 11 | None |
| 9 | 4 and 6 |

Apply the [height-zero gap rules](rank-column-gaps.md#what-the-preceding-site-can-do)
at i, with odd arriving pile and \(k=Z+2\) empty ticks. Lengths
3 and 7 for k are impossible. There is no interior visit through
k nine, and k eleven forces both visits. For k thirteen the only
candidate offsets here are 4, 6, 8. A visit at 8 requires 6.
[Reflection](rank-visible-splice.md#reflection) reverses the gap
and gives the same contact hypothesis at the other end, so 4
also requires 6. With a visit at 6, omitting 8 would leave five
empty ticks ending at j with even pile and height zero, impossible.
Likewise 4 is required.

To exclude all three visits, name the piles immediately before
j in order Y, W, V. Take missing sites empty. On ticks 3 through
8 the Y values are
\[
                         2,1,2,1,2,1.
\]
Each two supplied a singleton and reset to one. Thus W vanishes
on 3 through 7, by parity at the twos and the required gains at
the intermediate ones. Since \(Y(2)=0\) by the left tick rule,
\(W(2)=3\). Hence \(V(2)>0\) to drop W, and \(V(3)=1\)
by persistence and \(W(4)=0\).

The three empty ticks at j after the last visit end with
\(h_+\) at height zero. Their
[full descent](rank-column-gaps.md#a-descent-all-the-way-to-a-unit-gap)
gives \(W(8)=h_+\). Hence \(V(7)=h_++1\), at height zero
by subtracting these piles from p. But V vanishes at 4 and
6 by the left tick rule. A visit at 5 could only be a singleton
since \(W(6)=0\). Its own sender would reset to one and be
at most two by tick 6, too small. Thus V has three empty ticks
ending with odd pile at height zero, again impossible.

### The short transition bound has a real branching point

On the width-60 packed lap at site 28 take the drops at inverse
ticks 10958 and 166760. Both have \(p=30, Z=27\), and both
flanking episodes have \((a,b,h)=(5,2,2)\) with multiple
discharges. In both examples the gap state before the first
episode is one. Yet the first example gives \((H,T)=(0,1)\)
and the second gives \((1,0)\) with visits at 8, 14 and 20.
Thus even both contacts together and the incoming state cannot
extend the deterministic transition from a three to a five.
The checker replays these two examples and verifies the isolated
excursions on every retained gap through width 20.
