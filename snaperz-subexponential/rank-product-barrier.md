# A hard product check on compressed candidate strips

The [unmarked counter](support-product.md) has one product
check on the list of occupied runs of a site. In the notation
of the [even-width verifier](rank-single-reflect-even.md) it is
\[
          (b-1)I + q_* I - \gamma_* I=0.                       \tag{1}
\]
Here b counts ticks with an occupied left neighbor, I marks
more than one discharge, and \(q_*,\gamma_*\) denote the
proposed transfer and preceding right collision length at
the final discharge. The last two **signed terms** in (1)
are given separately, with zeros on single-discharge runs.

On separately given binary concatenation grammars, deciding
whether (1) holds everywhere is coNP-complete. This remains
true for candidate strips made of just four fixed pieces,
with two palindromic control words, one of them a single
periodic pulse train. Their two sides can be checked separately,
and even the piles inferred from the cuts are nonnegative and
obey the support and parity restrictions. The hardness is in
matching the two incoming data streams at one column.

The reduction below is from unsatisfiability of 3-CNF formulas.
This concerns a verifier on **arbitrary candidate inputs**.
It gives no hardness result for deciding the period from n,
for data known to occur inside packed laps or for nonlinear
checks with further bounds on the histories. These strips
have open boundaries. Even the valid strips in this family
[cannot be completed](rank-column-left.md#where-the-left-extension-fails)
to the left in the alternating sectors.

## Splicing two legal halves

Use the [eleven-column pieces](rank-column-left.md), numbered
from \(-6\) to 4, with cuts at sites 0 and 1 of heights D and H.
Each piece has 94 ticks. Let X and Y be two binary controls
with one letter per piece. In a piece with controls x and y take

* sites strictly left of zero and D from piece \((A,I)=(9-4x,0)\),
* H and the sites strictly to the right from \((9,y)\).

Use the common central support. Write the central pile as
\(1+H-D\), so no joint grammar of the central pile is needed.
Every support, adjacent support pair, collision mask, cut height
and cut increment has a grammar obtained by a constant-length
substitution from **one** of X and Y. The same applies to
all other pile histories. Each cut ranges between 0 and 45
and attains zero inside each piece. Both lists of boundary
symbols have the same valid continuations across arbitrary
joins as in the original construction. For palindromic X,Y,
the discharge reflection holds in every column strictly to
the left and right.

Three choices of \((x,y)\) are already valid pieces, since
the left data depend only on A and the right data off I are
independent of A. The fourth choice is \((1,1)\). Here the
central pile in the variable episode at ticks 13 through 25 is
\[
                  8,9,10,11,12,5,5,5,5,5,5,5,5 .
\]
Its right neighbor is empty at ticks 17 and 25. The left
neighbor first appears at tick 18. Support, parity and total
transfer over the episode agree with the cuts. But tick 17
should send eleven and reset to one. The proposed transfer
from H is seven and the next pile is five. The central update
and the receiving update at site 1 therefore fail on that step.
All other steps in every column work. This gives a second
decision problem equivalent on this family to (1), checking
all inverse updates of the strip, with the displayed boundary
conventions and the central pile implicit.

Indeed in the variable episode \(b=4+4x,\ I=y\). Whenever
\(I=1\) the proposed last transfer is four and the last
collision length is seven. Thus the left side of (1) is
\[
                            4xy .
\]
The three other episodes of each piece are fixed and satisfy
(1). The common key consisting of empty length and duration is
itself periodic with period four episodes. The product test
therefore asks whether X and Y have **no common one**. The
[finite check](rank-product-barrier.py) tests all joins,
including the locations and amounts of the illegal updates.

## A periodic probe of all assignments

Suppose a 3-CNF formula has v variables and c nonempty clauses,
each with at most three literals. Number clauses from zero.
Use base eight with one digit per clause. For each variable
make two possible weights. On choosing truth value d the
weight's j-th digit is the number of literal occurrences made
true by this variable in clause j. For each clause j also give
two independent bits choosing between zero and \(8^j\), and
between zero and \(2\cdot8^j\). There are \(m=v+2c\) bits.
No sum of chosen weights carries since each digit is at most
six. Write
\[
     T=4\sum_{j=0}^{c-1}8^j,\qquad P=2T+1 .
\]
The sum equals T exactly when every clause has at least one
true literal and the two extra bits supply its unique slack
to four. Every possible sum lies in \([0,P)\).

Write \(W(i)\) for the sum selected by the bits of i, from
least significant upwards. Make a length-\(P2^m\) string Z
with a one precisely at \(Pi+W(i)\) for each \(0\le i<2^m\).
Take \(X=Z\,\operatorname{rev}(Z)\) and
\(Y=(0^T10^T)^{2^{m+1}}\). Both are palindromes. There is
one common one in the first half per satisfying assignment,
and its mirror in the other half. In particular (1) holds
everywhere exactly for unsatisfiable formulas.

To construct Z with a small grammar, after processing j bits
keep the string trimmed to its first and last one, retaining
their untrimmed positions l and r. Initially use just 1 with
\(l=r=0\). For the next bit of weights \(w_0,w_1\) put
\[
                     a=w_0,\qquad b=P2^j+w_1 .
\]
Concatenate two copies of the trimmed string with
\(b+l-a-r-1\) zeros in between, and change the endpoints to
\(a+l,b+r\). The gap is nonnegative because the two copies
belong to disjoint sets of consecutive length-P blocks,
including after adding the new weights. Restore the padding
after the last step. All lengths have \(O(v+c)\) bits.
Use doubling for zero strings and repetitions, and exchange
children in a copy of the grammar for reversal. This gives
polynomial size and construction time. The construction also
admits a polynomial-length counterexample certificate, just
one bad index. On arbitrary input grammars read a specified
index by descending with rule lengths. This proves membership
in coNP as well as hardness.

    python3 rank-product-barrier.py
