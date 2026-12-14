# Counting with individual gaps and two-sided contexts

At width \(n=2m\), use the [rounded gaps](paired-gap.md)
\(g_i=(H_i-H_{i-1})/2\), \(1\le i<m\). Let D be the largest
number of distinct length-k factors divided by k over individual
gap words and positive k on the first phased packed lap, without
wrapping, and take at least one.

For each interior mark \(1\le i<m-1\), partition this lap into
at most K intervals. Different marks may have different partitions.
Fix a nonnegative radius L. In each interval form a bipartite graph.

* The left vertices are the distinct radius-L contexts of
  \(g_i\), including the center. Give each the bit
  \(A_i=[g_i=1]\) of its center.
* The right vertices are the corresponding contexts of
  \(g_{i+1}\), with bit \(B_{i+1}=[g_{i+1}=0]\).
* Join the two contexts at each time whose whole neighborhood
  lies in the interval.

**Condition.** In each connected component either all left bits
agree or all right bits agree. The choice may vary from component
to component. This holds trivially with singleton intervals.

**Theorem.** Under this condition the [counter](paired-verify-colors.py)
finds the period, midpoint bit and physical pulse count from n
alone in deterministic \(\operatorname{poly}(n,D,K,1+L)\) bit work.
It predicts just one history per gap and the phase. It takes no
pulse lists, context maps, partitions or radius as input.
Subexponential bounds on D, K and L remain open.

## Learning the components on a proposed block

Build the context grammars separately on a proposed block of
length T, using the current trial radius r. Pad with distinct
left and right end symbols. Each position with a truncated
neighborhood is unique in both words by the padding lengths,
so those edges are isolated. If the block is true, lies inside
one interval at this mark and \(r\ge L\), every remaining component
projects into a single component of the radius-L graph by
trimming contexts. Therefore the condition holds on this block.

For each rule of a gap grammar keep the list of all length
\(2r+1\) factors starting in the rule and ending there. At a join
concatenate the two child lists with at most \(2r\) crossing
factors between them. This builds the new grammar in polynomial
work in the grammar size and \(1+r\), including direct storage
of every different context.

Give every vertex its own color, distinguishing the two sides.
Project the two context grammars onto these colors. Find the
first mismatch by [compressed comparison](local_history_words.py),
merge the colors encountered, and repeat. Earlier matches stay
equal. Each merge follows a genuine edge. When the color words
agree, every edge has like-colored ends, so the colors are exactly
the components. The number of comparisons is at most one more
than the total number of vertices. This step never forms the
joint context word.

## Verifying the update

If a component varies on both sides return **inconclusive**.
Otherwise split the blocking bit \(F_i=A_iB_{i+1}\) into a sum
of two letter maps of the separate contexts.

* On a component with constant right bit b, use \(bA_i\) on
  the left and zero on the right.
* On every remaining component the left bit a is constant.
  Use zero on the left and \(aB_{i+1}\) on the right.

The product is now correct on the proposed block, even if
the block itself is wrong. Set \(F_0=F_{m-1}=0\).
Use the [free accelerations and overlap checks](paired-gap.md#finding-the-free-acceleration-from-one-gap)
on the individual records. Check the first frame directly and
verify for every gap that
\[
       (\Delta^2 g_i-a_i)+a_{i-1}+F_i-F_{i-1}=0.
\]
Here \(\Delta^2\) denotes the centered second difference.
Each equation has at most six [separately compressed terms](carry-return-linear.md).
With all earlier frames correct, the overlaps and free scan
force the previous and current gaps and accelerations. The
product maps give the true blocks at that time. The equations
then force the next gaps. Thus the first discrepancy returned
by a conclusive check is exact, even though the maps may use
future proposed records.

## Bisection and the radius budget

On an inconclusive block, bisect and check the left half first.
If it passes, compute the first frame of the right half literally
from the verified predecessor and check that half. Return the first
error as soon as found. Single frames always receive a direct
check. This recursion is exact even when the offer is false.

Start with budget B equal to one. Use radius \(B-1\) and allow
at most B bisections per offer. If a further split would be needed,
double B and retry the offer. Keep the raised budget for later
offers. No guessed bound on the complexity of false proposals
is necessary.

Indeed, the [return procedure](carry-return-patterns.md#discovery-and-termination)
stops by four laps. Repeat each partition across these laps and
take the union of the cuts, giving \(O(mK)\) cuts including the
seams. As soon as \(B-1\ge L\), an inconclusive **true** block
must cross one of those cuts. Every other visited inconclusive
block contains the first error, because no node strictly after
it is visited. At one depth the blocks are disjoint. Thus
\(O((mK+1)\log(p+2))\) splits suffice for any offer, with p
the packed period.

The logarithm of p is \(O(n)\) by counting tapes and phases, so
the budget stays polynomial in \(n,K,1+L\). Every attempt costs
polynomial work in the budget, log length and individual grammar
sizes. As the verifier returns exactly the first wrong frame,
the [gap counter's discovery bound](paired-gap.md#construction-and-checks)
applies unchanged to individual gaps, proving the theorem.

The [seven-frame obstruction](paired-verify.md) concerns fixed
equations valid on every earlier window. The maps here are learned
afresh on the proposed block. A mixed component gives no equation
and leads to a shorter block or a larger radius.

## Checks

    python3 paired-verify-colors.py

The checks compare all even widths through 18 against the scalar
reference, reject the incorrect width-16 proposal at its last
frame, vary the copy offsets independently, and test 503,316,480
compressed frames with and without a single final error.
