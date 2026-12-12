# Counting compatible lifts with few periodic pieces

A compatible projection of a Catalan input retains its first
\(m\) particles, in width \(m\), and agrees with the isolated
ordinary sweep at every nonnegative time. Consider a chain of
projections
\[
 1=m_0<m_1<\cdots<m_s=n
\]
where each larger projected input is compatible with the
preceding one. Call this a tower. For each phase convention
use positive-time terminal bits, starting with time one.
Take the shortest period of the terminal bits, which may be
[shorter than the state period](terminal-observation.md).

**Theorem.** Given a width-\(n\) input and bounds \(K,B,R\),
the [counter](peak_gap_tower.py) recognizes exactly the
following class.

* The input is erodible.
* It admits a tower with steps \(m_{j+1}-m_j\le K\).
* At every proper level, the primitive terminal word can
  be split by at most \(R\) breaks into consecutive pieces
  of periods at most \(B\). A piece can end partway through
  its period. The last level has no such restriction.

For a positive instance it constructs a witnessing tower,
the primitive ordinary period, the primitive terminal period,
and a program for signed-time ordinary states and arbitrary
positive-time terminal counts. Construction and queries use
\[
 4^{O(K)}\,\operatorname{poly}(n,B,R+1,\log(|t|+2))
\]
bit operations. No tower, driver history, state period,
factorization or terminal segmentation is supplied. The bound
is subexponential if \(K=o(n)\) and \(B,R+1=\exp(o(n))\).
One sufficient condition at a level is at most \(R\) cyclic
mismatches against a shift by some lag at most \(B\). Cutting
after these mismatch positions gives the required pieces.

For example, the input
\[
 (5,0,0,2,0,0,1,0,2,0,1,2,0,3,1,0,0,1,1,1,1,2,1,1,0,1)
\]
succeeds with \((K,B,R)=(9,1,2)\). The successive widths
are \(1,9,17,26\), with state periods \(1,35,105,525\).
There are 461 terminal visits on the final lap. Thus distinct
successive period gains occur even after the initial lift.

The packed root at \(n\ge3\) fails the promise for \(K<n-1\).
Indeed neither of the consecutive cuts \(m-1,m\) is balanced
there for \(2\le m<n\). The theorem requires just those cuts
for each compatible extension of an erodible parent. Thus it
does not give a subexponential canonical count.

## One candidate edge

For \(m<j\) project the source to \(j\) particles. Its projection
to \(m\) is the already counted smaller input. Use the
[two-cut theorem](two-cut.md) with \(k=j-m\). At the lower
primitive terminal period \(d\), use the word of length \(d\)
already computed. Use \(P\) for the lower state period.
A compatible extension requires the initial two-cut split,
because the lower orbit is erodible. This gives an active
Catalan state \(y\) on \(k+1\) places. Each successive
positive-time lower terminal bit drives it by
\[
 T_1=A,\qquad T_0(1,z)=(1,A z)
\]
with other zero-bit inputs rejected. The output bit is the
last entry of the new active state. Thus even a disagreement
before the end of one lower lap is detected.

Each letter and each word acts by a partial injection. From
the supplied active state iterate the word until failure or
the first return after \(q\) copies. At most
\(C=\operatorname{Catalan}(k+1)\) copies are needed. A
failure excludes the edge. For a return the upper period is
\[
 P'=\operatorname{lcm}(P,dq).
\]
Indeed the lower state must return in a multiple of \(P\),
hence in whole copies of the word. At whole copies the active
state returns precisely in multiples of \(q\). The upper
driver consists of the concatenated outputs on these \(q\)
copies, reduced to its primitive period \(d'\mid dq\).

During evaluation mark all active balanced cuts seen.
By the [contact criterion](periodic-contact-transfer.md) and
the two-cut identity for contacts, all active cuts must be
marked and this suffices for erodibility. Conversely compatible
projections of an erodible upper row are erodible since their
proper contacts are inherited. Thus intermediate erodibility
tests never discard a required path.

## Bounding the cost at a single edge

The implementation stores a piece by one short binary list
and a binary length. Each piece begins at the start of its
own list, repeated to that length.

1. For a piece of period \(b\le B\), run its first period
   repeatedly until failure, the end of the piece, or the
   first return at an aligned boundary. Partial injectivity
   guarantees one of these within \(Cb\) ticks. At a return
   the whole output piece repeats with the discovered
   period. Use division with remainder and an endpoint
   lookup for the final partial copy. Every observed
   contact has been marked. Concatenating over at most
   \(q\le C\) complete drivers gives at most \(C(R+1)\)
   output pieces, of periods at most \(CB\).
2. A comparison with any cyclic shift is cheap. Align the
   two copies' breakpoints and compare their short periodic
   lists at the correct phases. On each aligned interval,
   compare only up to the least common multiple of the
   two list lengths, at most \((CB)^2\). This gives the
   first disagreement, or equality, without reading the
   interval's whole length.
3. No large factorization is needed to extract the primitive
   period. At level zero the period is one. All prime
   factors of the candidate \(dq\) come from earlier \(q\)'s
   or this one, each bounded by the appropriate Catalan
   number. Trial division suffices. Starting with \(dq\),
   remove each prime factor while a comparison at the
   shorter shift gives equality. The least period of a
   cyclic word divides every period, proving the result.
4. If this is a proper level, compress the primitive prefix
   afresh. From each current start, try every lag up to \(B\)
   or the remaining length. The first noncyclic discrepancy
   at \(i\) against lag \(b\) means a periodic prefix may
   extend to just before \(i+b\). Choose the longest such
   prefix and repeat. This minimizes the number of pieces.
   Indeed taking a longer first piece may skip several
   pieces of any optimal solution, and a remaining suffix
   of a skipped piece still has the prescribed period.
   Stop and reject the edge if more than \(R\) breaks
   are required.

All periods here have \(O(n)\) bits by the size of the
Catalan state spaces. Each step uses polynomially many
operations in \(n,C,B,R+1\), including the repeated-word
comparisons.

## Finding a chain and querying it

Test the projected widths in increasing order. For each
width, test at most \(K\) predecessors already reached.
A successful edge always computes the same primitive
driver up to the chosen time convention, since its upper
source is fixed by the original input. Thus one success
per reachable vertex suffices. The resulting dynamic
program gives both recognition and a certificate path.

To query time \(t\), start at the singleton. At an edge
compute the active state at time \(t\bmod dq\) by using
a prefix of the same repeated driver and the same piece
operation. Join it to the already computed lower state.
Induction gives the full upper state. Terminal counts for
nonnegative \(t\) are sums of complete and partial copies
of the final driver pieces.

Use `tower_count(x, max_added=K, max_period=B, max_breaks=R)`
and read `period`, `terminal_period`, `at(t)` or `visits(t)`
on the result. A negative instance returns `None`. Run
`python -m unittest peak_gap_tower_test` for independent
checks of every short projected graph through width seven,
the two-gain example, a period-146 state with terminal
period 73, and pieces of length \(10^{120}\).
