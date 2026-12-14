# Two unmarked lists suffice with one sparse bit on collisions

Use the packed inverse lap. At each nonhead site, let
an occupied episode have a ticks of initial waiting,
b left hits, birth pile h and duration \(m=a+b\).
Its preceding empty stretch has length e. In the
incoming collision mask A its b hits form one run,
with preceding zero length \(R=e+a\). Use cyclic
indices on the episodes.

Let \(Q\) mean visible and of duration greater than one,
as in the [prediction theorem](rank-flux-erasure.md).
Put a single mark on the hit of an episode i when
\[
  C_i= Q_i [b_i=1]\,
       [a_{i+1}>0]\,[a_{i+1}+b_{i+1}>2].
\]
There are no other marks. In particular we omit
the positive-wait test P on all runs, and even a
single hit with Q one needs no mark if the next
episode is ordinary or a single wait and a single hit.

Take three separate words per site.

1. The mask A with just the C marks above.
2. The complete numerical list of a, including zeros.
3. The complete numerical list of m, including ones.

The last two words have one letter per episode.
Neither has any marks. One can use the list of e
instead of the list of a, with independent choices
at different sites.

**Theorem.** The maximum factor ratio of these
words and the prediction score F are bounded by
polynomials in each other and n. Consequently one
may also use just the C-marked mask and a separate
binary support word for that site. That word gives
the e and m lists by taking run lengths.

At even widths the bit C vanishes. At odd widths
this trades the P and Q labels of the
[positive wait theorem](rank-wait-positive.md)
for fewer labels on A and longer unmarked lists.
It also works with Q itself as the only mark on A,
using the shorter decoding rule below. The theorem
does not settle subexponential growth for these
inputs or for the [two remaining tests](rank-product-windows.md).

## Synchronizing the lengths

Use the [factor bounds](local-history.md#4-bounding-the-number-of-phrases)
and [grammar operations](rank-multiple.md#three-readings)
as usual. Small means a grammar of size polynomial in
the given factor ratios and n. The prediction theorem
gives the full list of \(R,a,b,Q,W\) from F, where W
is Q in reflection. This supplies all proposed words
with bounded scans and binary doubling. In particular
the extra numerical lengths use \(O(n)\) bits.

In the other direction the mask gives \((R,b,C)\).
By [reflection](rank-gap-odd.md#an-erased-clock)
its reversal on the episode list gives \((J,h,C^*)\)
where \(J_i=a_i+e_{i+1}\) and \(C^*\) marks the same
condition in the reflected direction. Use
\[
               R_i-J_{i-1}=a_i-a_{i-1},
        \qquad J_i-R_i=e_{i+1}-e_i .
\]
Apply [addition](additive-history.md) to either
identity, using the supplied list on its right.
Integration from one true initial letter uses only
the distinct letters of that list as states. This
gives the small word \((R,J,a,e)\).

Apply addition again to \(a+b=m\), keeping R by
opposing extra coordinates on the a and b readings.
This gives \((R,a,b)\). Since \(e=R-a\), it also
supplies \((R,b,J)\) by a one-letter shift. This
step uses just the unmarked part of the mask.

## Attaching the sparse bit

Apply the [three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
on the episode list with shared fields \(B=(R,b)\)
and \(K=J\). We have the three small words
\[
                (B,K),\qquad (B,C),\qquad (K,h,C^*).
\]
Our target is \((a,Q)\) together with B and K.

On any interval B and K determine a up to one
initial value by the first difference equation.
The number of possible initial values is bounded by
the size of the grammar of \((R,a,b)\). At a fixed a
list, either auxiliary reading determines Q up to
one boundary bit as follows.

From C work backwards. Use Q one if \(b>1\) and
Q zero if \(a=0,b=1\). Otherwise \(a>0,b=1\), so
Q is exactly the right support just after this drop.
Indeed in a silent wait it is zero, while a visible
wait ending with a single hit sends positively by
the [single-hit rule](rank-flux-erasure.md#fewer-places-to-label).
This support persists through the next birth.

* If the next episode is ordinary, its initial right
  support tests whether its b exceeds one.
* If the next episode has \(a=b=1\), its initial
  right support equals its Q. A visible such episode
  must have right support on its unique waiting tick.
  Otherwise it would discharge positively there and
  could not drop one tick later. A silent one has no
  such support.
* In all other cases use C at the current hit.

This needs only the last Q as a possible boundary
bit. In reflection use exactly the same decoder with
\(h,C^*\) and reversed a, giving W from one boundary
bit. Then Q equals W at positive waits and tests
\(b>1\) elsewhere. If the original masks instead
carry Q everywhere, read Q or W directly and use
the same final rule.

Thus both ambiguity bounds in the lemma are
polynomial. We obtain \((R,b,J,a,Q)\), giving the
full P and Q marks on A and the positive visible
wait list by filtering. The positive wait theorem
gives F. No induction in the number of sites is needed.

## Checks

The [checker](rank-wait-two-lengths.py) tests both
directions of the sparse rule, the length identity
and the recovered Q values on packed laps through
width 36. Counts are over nonhead sites.

| Width | Episodes | Q ones | Q ones with one hit | C ones |
|---:|---:|---:|---:|---:|
| 25 | 11,987 | 6,724 | 402 | 200 |
| 29 | 38,050 | 22,993 | 1,734 | 951 |
| 31 | 439,817 | 264,811 | 30,022 | 15,294 |
| 35 | 875,746 | 517,268 | 55,157 | 32,720 |

    python3 rank-wait-two-lengths.py
