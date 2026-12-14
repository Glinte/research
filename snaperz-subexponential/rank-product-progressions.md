# Checking independent periodic discharges without forming a joint word

The [unmarked counter](support-product.md) only predicts
adjacent support pairs in the two directions of time. Its
arithmetic test can be inconclusive when both marks keep
changing over repetitions of the same support pattern. We can
also accept independent changes with large, even coprime,
periods when each mark comes from a small number of arithmetic
progressions. We only require this description on particular
intervals with long repeated patterns.

The [counter](rank-product-progressions.py) starts from n alone.
Let D be the largest individual factor ratio of the words
\((s_i,s_{i+1})\) on the inverse packed lap from the root, with
zero exterior support. As usual take the largest number of
different length-k factors divided by k over positive k,
without wrap and taking at least one.

**Theorem.** For every width the packed period, midpoint bit
and pulse count take deterministic \(\operatorname{poly}(n,D,L)\)
bit work for the scale L defined below. The counter discovers
the histories and needs no scale as input. Growth of these
parameters on packed laps is open. The [hardness example](rank-product-barrier.md)
shows why some property of the inputs matters when checking
arbitrary compressed proposals.

At **even width** one can equivalently use the individual
collision masks with just a mark on every singleton episode
of the **left** site. The [left ticks](rank-single-even.md#what-c-alone-gives)
of a collision mask locate every nonsingleton episode. With
the marks this gives the full left support. On positive ticks
the mask gives the right support. On empty ticks fill the right
support backwards by persistence, starting with zero at the
return. This uses one phase bit, one-tick margins and a final
right bit, with at most a constant number of exceptional starts
at the ends. At the head the left support is constant one.
Conversely the marked mask is a bounded-window function of the
adjacent supports. In particular no marks locating the first
left collision of a longer episode are needed for this test.

## What to bound

At each receiving site take the list of [records](support-repeat.md#what-the-two-pairs-know)
from the packed root. Each consists of z consecutive empty ticks
followed by m consecutive occupied ticks. Omit any final empty
stretch. Use the same four separate scalar words as in the
[product check](support-product.md#turning-the-discharge-check-into-a-product).

| Word | Letter in a record |
|---|---|
| A | b minus one, where b counts occupied ticks with a positive left neighbor |
| B | I, the bit for more than one discharge to the right |
| F | \(I q_*\), using the amount sent at the final discharge |
| G | \(-I\gamma_*\), using the collision length immediately before that discharge |

Say an integer word on an interval has a **progression bound L**
if one can choose a modulus \(1\le r\le L\) and one default
letter per residue modulo r with this property. Within each
residue, for each other letter list its positions in increasing
order. The differences between consecutive positions form
at most L constant runs. There is no bound on a difference.
For example a pulse every \(2^{64}+1\) positions in a constant
background has bound one. This property passes to subintervals,
rotating the residues if necessary.

Take the least integer \(L\ge1\) permitting this choice at
each site. Tag the common key \(C=(z,m)\) by the record index
modulo some \(1\le q\le L\). Require **either** the original
[component condition](support-product.md) for this tagged
key at scale L **or** the following condition at that site.

Consider every dyadic length k and record start u with
\[
         [u-128Lk,u+128Lk)\ \text{inside the list}.
\]
Require that tagged C on this large interval have a period at
most k to apply the test. Also require that in
\([u-3k,u+7k)\) some one tagged key occurs with two distinct
A values and with two distinct B values. **Only when both
requirements hold**, each of A,B,F,G restricted to
\([u,u+k)\) must have progression bound L. Each restriction
may use its own modulus and defaults.

## Exact arithmetic for an interval

Given a grammar for one operand try all r through L. A summary
of a grammar node given its starting phase stores, for each
residue and letter, the first and last positions and the
run lengths of their successive differences. Store an overflow
marker when the latter list grows past L entries. At a join
translate the positions of the right child by the size of the
left child and insert the one new gap between the occurrence
lists, merging equal adjacent gaps. Overflow persists under
extension. At the root reject this modulus if a residue has
more than one overflowing letter. Otherwise use the overflow
letter as default where present, and zero where absent.

Use the default as a constant on the progression for its
residue. Add the difference from the default at positions of
each exceptional letter. Its first position is a singleton,
and each constant run of gaps contributes one progression of
further positions. This gives a signed sum of weighted finite
progression indicators. For g grammar rules there are at most
\(O(g L^2+L)\) terms and only \(O(gL)\) summaries per modulus.

Form the residual
\[
                             R=AB+F+G
\]
as another such sum by intersecting the progressions for A
and B in pairs. Intersections use the ordinary congruence
test modulo the gcd of their steps, then a modular inverse
and clipping to the two finite ranges. To certify the entire
interval, intersect the terms of R with each other and sum
the coefficient products times the intersection sizes. This
is exactly \(\sum_i R_i^2\), which vanishes precisely when
every required equation holds. All steps are polynomial in
grammar size, L and bit lengths. The resulting progression
steps may be much larger than L. Their bit lengths stay
polynomial since each test combines at most four input steps.

## Why the interval condition suffices

Run the [ordinary scan](support-product.md#sum-certificates)
for \(AB+F+G=0\) using scale \(M\ge L\), with two changes.
First try the progression certificate on the whole input.
If that does not prove the identity continue as before.
Second, where the large-margin class test would reject a
block \([u,u+k)\), try the progression certificate on just
that block. On success skip that block without inserting any
row into the sum basis. It is an independent proof of the
skipped positions, so all uses of earlier verified letters
and successful bases remain sound.

Suppose a true prefix reaches this second test. It has a
margin of \(512Mk\) in each direction and a previous member
of the same group with start v. By the rule and bin matches,
the A and B readings, each with its tagged key, at \(u+t\)
come from \(v+t+\alpha\) and \(v+t+\beta\) respectively,
with
\[
              |\alpha|,|\beta|<\lceil k/4\rceil,\qquad
                           \alpha\ne\beta .
\]
Indeed equal translations do not need the class test.
These equalities hold at least for \(|t|\le256Mk\).
In particular \(C(u+t)\) agrees with both translated keys.
Comparing at t and \(t+|\alpha-\beta|\) via the same index
near v gives the required period on the large interval.

The class test first checks the key and two immediate
neighbors on each side on \([v-2k,v+6k)\). Failure therefore
already requires a key with both A variation and B variation
there. Translating the A witnesses by \(-\alpha\) and the B
witnesses by \(-\beta\) into the coordinates at u preserves
the shared key and puts all witnesses in \([u-3k,u+7k)\).
The progression condition now gives a certificate on the
current block. In the alternative component case the original
class test succeeds directly.

Passing a genuine prefix can only shorten the available
margins, and larger M still permits all required moduli.
Thus no genuine prefix is lost at \(M\ge L\). The number of
descents is still bounded by the old count of independent
rows and boundary blocks, since a new test either skips or
rejects. Each trial costs polynomial work. The original
[doubling and prediction proof](support-product.md#discovering-the-scale-and-the-lap)
gives the claimed time bound, trying every tag modulus up to M.

## What changes on the drifting example

Take the [eleven-column construction](rank-column-left.md)
with one variable episode and three fixed ones per piece.
Write \(p=2^j+1,\ q=p+2\) for the coprime periods of its two
controls. In the variable episodes the four words read

* \(A=7\), changing to 3 on multiples of p,
* \(B=[q\mid i]\),
* \(F=2B,\ G=-9B\), except \(F=4,\ G=-7\) at the common pulse.

With modulus four this gives bound four even on the whole
central list. In contrast the original component condition
fails at every fixed scale for sufficiently large j. For any
fixed tag modulus h, consecutive variable records spaced
\(4h\) apart in record indices have equal tagged neighborhoods
wherever the margins fit. On one such progression through
the middle there is ample room for both marks to vary, for
example the progression through the common pulse, since
\(h<p,q\). The joint word of the two marks has factor ratio
\(\Omega(2^j)\) by the two phases. This is a separation of
tests on local records, with no claim that these strips occur
in a packed trajectory.

The [checks](rank-product-progressions-check.py) use these
operands with \(j=64\), test corruption at both ends, force a
local arithmetic certificate inside a failed class scan and
compare the counter with direct sweeps through width 14. They
also test a compressed history of \(28\cdot2^{35}\) ticks.

    python3 rank-product-progressions-check.py
    python3 -c "from runpy import run_path; print(run_path('rank-product-progressions.py')['ProgressionCounter']().packed(14))"
