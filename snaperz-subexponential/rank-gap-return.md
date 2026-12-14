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
