# Stopping a phase prediction at its first certified hit

The [synchronized XOR learner](carry-return-xor.md) can leave
arbitrary later predictions, including extra words and wrong
phases, while still computing **both** physical statistics.
A regular stopping test on the current state suffices. Two
versions use an idle layer and an ordinary last phase. For the
latter one extra bit handles terminal parity. Extra modular
passes recover the **exact** visit count when desired.

## A first-hit query

Consider a finite permutation with a distinguished root, updated
by a bounded-state scan, and a regular language of stopping states.
Here the scan state count and alphabet may grow polynomially with
width. Require the stopping language to meet the orbit. Suppose
it first does so at time \(q\), with the root at time zero.

Within any trial use the same path parity and equal-price checks.
Along with finding the first prediction error at \(t\), find
the cheapest **odd** word in the stopping language, say at \(h\).
An absent hit or error has infinite price. If \(h<t\), return
the hit, which is correct by agreement below \(t\). If the two
prices are equal and finite, correct the error first as usual.

To compute the hit, follow an individual path and the deterministic
language recognizer. Maintain a vector of path parities at all
current nodes for the same word. Group attempts by individual
node and recognizer state, retaining a cheapest basis in each group.
At the end require an accepting state and an odd final component.
For every fixed continuation this component is a linear functional
of the vector. Thus the usual [cheapest basis](carry-return-union.md)
argument preserves a least witness.

The resource proof still uses the **final** diagram size. No true
insertion later than \(q\) can be required. Indeed a first error
later than \(q\) would already allow the stopping test to succeed.
At every cut, all the minimum suffixes used to create canonical
nodes therefore occur as first endings of prefixes in the true
list through \(q\). These same prefixes have the same first endings
in the final effective prediction. Additional predictions cost
more than \(q\). The [formal rank argument](carry-return-xor.md#why-the-final-graph-bounds-all-trials)
applies to that prediction, so its width still bounds the
number of unforced nodes of any trial. Forcing all ancestors
of a genuine prefix also works unchanged.

## Two stopping languages

The [implementation](carry_return_halt.py) offers these versions
with the ordinary XOR key rule.

* In the [alternating layers](facilitated-sweep.md) keep the
  parity of the next layer followed by the \(n\) particle gaps.
  Apply the indicated disjoint involutions and toggle the parity.
  This is a permutation. Both it and its inverse use one-letter
  delay, choosing the active pairs by the first bit. The stopping
  predicate says the next layer fixes all its pairs. This is
  regular, since a scan can reject upon any changed left gap.
  By the idle-layer theorem \(p_n=q+1\), and \(\epsilon=1\)
  exactly for even \(p_n\) and last gap one at the hit.
* For ordinary rows append a counter modulo \(a\), starting
  at zero. Use
  \[
       (x,b)\longmapsto
       (y,b+[y_n=1]\bmod a),\qquad y=A x
  \]
  with the final coordinate numbered \(n\). On a forward scan
  the final carrier already gives \(y_n\) when the counter is
  read. In reverse start from the counter, then the last cell
  of \(y\), allowing the old counter to be emitted immediately
  and the inverse sweep to continue. Stop when the physical row
  equals \(A^{-1}R_n\), regardless of the counter. This is the
  first such time at \(q=p_n-1\). The counter then gives the
  visits modulo \(a\), with one extra visit to add at \(n=1\).
  The omitted final arrival at the root has terminal zero at
  every larger width. Thus \(a=2\) gives the physical doubling
  bit for \(n>1\), and the width-one bit is zero by convention.

For example, the ordinary parity trial at width thirteen certifies
the hit at time 128 after 109 insertions with no split. Its next
error is an extra prediction at time 137. The completed physical
period and pulse count are already determined. This illustrates
why the final prediction need not recognize the orbit exactly.

## Exact visits

One can repeat the ordinary procedure, combining the results modulo
\(2,3,\ldots,4n\) by the Chinese remainder theorem with common
divisors. Skip divisors of the current modulus and stop as soon
as that modulus exceeds \(p_n\). This always suffices since the
number of visits lies in \([0,p_n]\).

For \(n\ge2\), the least common multiple through \(4n\) is at
least \(\binom{4n}{2n}\), which is at least \(2^{4n}/(4n+1)>4^n\).
Indeed each power of a prime contributes at most one to the
prime's exponent in this binomial coefficient by the factorial
formula. The Catalan bound gives \(p_n<4^n\), and width one is
direct. Thus the total work is polynomial in \(n\) and the
largest final diagram over the queried moduli. Neither this
size nor the single-modulus size has a proven subexponential
bound.

Run the tests in test_carry_return_halt for the two transducers,
minimum hits with cancellations, physical counts through width
twelve, the partial prediction at thirteen and exact visits
through width eight.
