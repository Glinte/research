# Two collision clocks for a strip with an arbitrary starting row

The [strip reduction](rank-strip-queries.md) needs the first
hit of a height by the last particle, subject to a deadline T.
It needs the row there too. Here is a [backend](rank_clip_clock.py)
using only separate predictions of collisions on each edge in
each time direction. The two directions need not be reversals
of the same orbit.

This gives a sufficient bound on observations **only to the
right of free prefix cuts, only on the remaining times of
their free gaps**, with no pooling across gaps. In particular
on those intervals the four collision words around a site
may have large joint factor ratio. Nested repetitions on
independent clocks can still pass.

## A packed criterion

Let M count [productive prefix types](rank-gap-leaves.md).
Use ordinary packed outputs and write \(C_i(t)\) for the bit
that sites \(i-1,i\) are occupied, with exterior zeros.
Write \(\bar C_i(t)=C_i(-t\bmod p)\).

Take a maximal free gap of a rank cut c. In this gap particle
\(c+1\) stays at a fixed site q. Begin at the first output by
which all lower cuts have met within this gap, and end with
the last free output. Ignore gaps without that first output.
This includes the first output immediately before the
[gap tail](rank-gap-queries.md). At each site \(i\ge q\)
use just this interval and the four records
\[
                       C_i,\bar C_i,C_{i+1},\bar C_{i+1}.
\]
Compute the following scores separately on each interval
and site and take their maxima, with minimum one.

* E is the factor ratio on **each record separately**.
* R counts different joint length-k factors divided by k
  only where **at least one record on the factor** is
  farther than L edits from any [nested repetition](rank-power-words.md#the-promise-used-for-the-bound)
  of depth d and width L, allowing trimming. Take all k.

**Counting theorem.** From n alone there is a deterministic
algorithm taking
\[
          \operatorname{poly}(n,M,E,R)\,
                2^{O((d+1)^2)}(nL)^{O(d+1)}                  \tag{1}
\]
bit work to compute the packed period, midpoint indicator
and pulse count. In particular it would suffice to prove
\[
      \log(MER)=o(n),\qquad d=o(\sqrt n),\qquad
                       (1+d)\log L=o(n).
\]
The three growth conditions remain open. The result uses
no bounds on the joint occupancy words of these intervals.
For implementation with a selected fixed depth use

    from rank_clip_clock import ClockPowers
    from rank_strip_queries import StripCounter
    print(StripCounter(ClockPowers(depth=2)).packed(21))

## Starting both clocks away from the packed root

First take an arbitrary Catalan row y of width r. Let A be the
ordinary sweep, I its inverse, and D the
[particle retiming involution](family-reversal.md#1-retiming-on-arbitrary-mass-shells).
Use the other involution \(B=D A^{r-1}\), which reverses A.
Write \(Y(t)=A^t y\) and \(X(t)=I^t B y=B Y(t)\).
The position of rank j in \(X(t)\), numbered from one, is
its position in \(Y(t+r-j)\). In particular the **last
particle has the same position** in the two rows at each
time. Applying B to a computed X endpoint gives the Y endpoint.

At site edge j let U and V be the collision bits on X and Y
respectively. Let \(P_j\) be the mass strictly before j in X,
\(S_j\) its support at j, and set
\(b(t)=t+r-P_j(t)\). Since \(D X(t)=Y(t+r-1)\), the
[reflected support rule](support-mirror.md#what-one-edge-sees)
reads V on the interval \([b(t),b(t+1))\). When U is one
the interval is empty and the mass increases by one. Otherwise
V emits a zero followed by the number of ones equal to the
rightward flux. In particular \(V(b(t))=0\). There is always
a next emission since \(b(t)\ge t\).

As in the [clock decoder](rank-mask-clock.md#a-bounded-clock-comparison)
let z count zeros strictly before its argument, and c count
10 transitions ending at or before it, starting with a
fictitious preceding zero. With \(a=b(0)=r-P_j(0)\), use
\[
 \begin{split}
 z_V(b(t))&=z_U(t)+z_V(a),\\
 S_j(t)&=S_j(0)+c_V(b(t))-c_V(a)-c_U(t).
 \end{split}
\]
Indeed each positive transfer creates an occupied site and
consumes one complete nonempty V run. Each 10 transition
on U ends an occupied episode, even if it started before
time zero. The initial V word of length r is known by
literal sweeps. For internal j we have \(0\le a\le r-j\).
Thus the adjustments to the zero count and transition
parity are known constants, even for an initially occupied
site. The reader implements them on the U side, modulo
the least even integer greater than r and modulo two
respectively.

## Checking a proposed extension and a height limit

At a literal tick t predict \(U(t),V(t+r)\) for all internal
edges. Obtain the latter from \(D X(t+1)\). The bounded-offset
test for a matching V zero and the adjacent mass updates of the
[clock verifier](rank-mask-clock.md#checking-all-updates)
are unchanged. At t zero the selected offset a and support
are forced by the supplied initial row and constants. On a
verified prefix they are fixed by the same readings as before
extension. Induction therefore forces the X rows. Retiming
the final X row and stepping backwards through at most r
V columns checks the remaining predicted V bits, including
any emitted beyond the query.

Assume the last rank starts strictly below height h, clamped
to r. Require \(P_h=r\) on every **input** tick of a proposed
extension. This tests that no interior tick is a first hit.
A hit on the endpoint is allowed and ends the query. At a
short literal check use the same test. The answer is the
earlier of the deadline and the first hit, with its exact
ordinary row.

The [online prediction argument](rank-mass-cuts.md#scale-and-discovery)
still applies, with horizon T in place of a return. At a
round boundary save the current X row. If it has occurred
at an earlier boundary, that cycle has been checked and
contains no hit. Reduce the deadline to a time strictly
inside the certified prefix by taking a remainder. Read
the X masses at that time directly from the annotations,
then apply B. A repeated row is an optional shortcut.
The algorithm does not need to detect all such rows.

For a general query let s be the actual stopping time.
Use local E and R as above on the four words U,V for
neighboring edges over \([0,s)\). The count of distinct
future windows in the annotations costs only a polynomial
factor as in the [power bound](rank-power-clock.md).
At most r more starts per factor length meet the part of
V predicted beyond s. The same observation bounds the
shifted prediction word \(V[r,r+s)\). Thus the cost of a
query is bounded by the expression in (1) with n replaced
by \(r+\log(2+T)\), M omitted and the local scores used.
The bound only needs histories through the **actual** hit.
The detector may try longer false proposals but uses
budgeted verification on them.

## Placing the two readings on a packed gap

Consider a [genuine strip query](rank-strip-queries.md#querying-a-suffix)
on ranks \(a+1,\ldots,a+r\) starting at absolute ordinary
time u, with its initial site translated to zero. The
strip reduction ensures that, up to the stopping output,
its motion agrees with that part of the packed row.
Its exteriors are free on the inputs. The input dates
are contained in the gap interval in the theorem. Indeed
the completed lower contacts at the prefix split precede
the suffix scan and the scan stops before that split closes.
The same is true of queries made for an interior read.
If a memoized prefix has different occurrences, use the
one witnessing the current computation.

Put \(b=n-a-r\). On local dates \(0\le t\le s-r\) the
rank-j reading of X is from ordinary time \(u+t+r-j\)
on global rank \(a+j\). This is precisely that rank
on the **global** inverse packed trajectory at time
\(u+t-b\). Indeed B of width n fixes the packed root
by the two ramps. In that trajectory the same rank uses
ordinary time
\[
                      u+t-b+n-(a+j)=u+t+r-j .
\]
Thus local V reads \(C_i(u+t)\) and local U reads
\(\bar C_i(u+t-b)\) at the translated edge i.

Here is the spatial detail in that assertion. Keep only
sites between the fixed first position of the strip and
the maximum last position over its ordinary inputs.
Outside these sites the local records on the retained
dates are zero. Ranks to the right, if any, have a fixed
first position throughout the input dates, strictly beyond
the maximum. Ranks to the left also stay strictly outside.
For a reflected neighboring rank the ordinary date needed
can lie just outside the input interval. To avoid any
such issue discard the first and last n dates of the query.
Then **all global ranks** in that inverse row are sampled
on input dates. We have the claimed correspondence on the
remaining dates, with fixed zero projections at unused
edges. For the site just after the maximum the local pair
is constant. At a used site its translated index is at
least q. Only \(O(n)\) starts per factor length touch the
discarded dates.

For a local k-factor on the retained dates, read the
unshifted four packed records on the interval starting
b ticks earlier of length \(k+b\), inside the same gap.
This determines the local factor by trimming and setting
any unused edges to zero. A difficult local factor forces
this enlarged factor to be difficult by heredity. Hence
at most \((k+b)R+O(n)\) different difficult words occur,
and the individual ratios are bounded by \(E+O(n)\).
All scores here refer to **one** gap. If the retained
interval is empty the same bounds hold by its short length.

There are \(\operatorname{poly}(n)(1+M)\) queries and
their deadlines have \(O(n)\) bits. Applying the query
bound proves (1), including the midpoint access. Use
the same [interleaving](rank-power-clock.md#uniformity)
over depth and width as for a single lap. It suffices to
race the entire counters, with a common upper bound n
on all strip widths.

## Checks

The [tests](test_rank_clip_clock.py) compare all short
predictions at widths two and three and the retimed rows
and clips for all Catalan starts through width five.
They compare each possible height from every Catalan start
through width six at deadline 44. A period-three example
uses deadline \(3\cdot2^{91}+2\). The packed wrapper
also checks random access to every row through width 15.

At width 25 a call on ranks 17 through 22 has a horizon
of 419 ticks. Cut 16 stays free from output 493, and all
lower cuts have met by output 508. Starting there, the
test checks the isolated ordinary row against the entire
419-tick interval. On its 369 interior ticks it also checks
the inverse row against the global lap at ordinary time
\(3-508-t\bmod p\), including the nonzero shift for the
three ranks farther right.

| Packed width | Period | Calls | Repeated-row shortcuts | Literal strip steps | Copied strip steps |
|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 194 | 25 | 474 | 0 |
| 21 | 1874 | 268 | 33 | 658 | 0 |
| 25 | 3753 | 479 | 61 | 1488 | 4 |
| 26 | 4692 | 587 | 83 | 1771 | 2 |
| 29 | 11279 | 1392 | 149 | 8054 | 90 |

Counts include repeated requests but exclude the work of
the prefix caller and steps skipped by cycle arithmetic.
These small samples do not demonstrate an asymptotic speedup.

    uv run --frozen pytest -q test_rank_clip_clock.py test_rank_strip_queries.py
