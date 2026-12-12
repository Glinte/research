# Ordered endpoints and the exact nesting depth

Work on the [tree contour](rank-contour.md), starting at the
all-one configuration O_n. In this order the chords that restore
the ordinary sweep have the following properties.

* The smaller depth is always the **first** endpoint.
* At each gate i list the first endpoints in contour order, and
  separately do the same for the second endpoints. **Pair the
  k-th with the k-th.** The two lists have a common description
  in terms of a width n-1 scan.
* Each of the 2(n-1) lists has polynomial bit cost for rank and
  select, including preprocessing. Hence every interlacement
  row on this gate is a difference of two index intervals with
  polynomial-time endpoints. Both the number of crossing pairs
  and the number of strictly contained pairs can be obtained
  for a given chord without enumerating any others.
* The maximum number of chords strictly nested in one another
  is **n-3** for n>=3. Thus exactly n-3 queues suffice if
  assignments to queues are unrestricted.

These properties concern a fixed linearization at O_n. The
[interlacement formula](rank-surface.md) works from this origin
too, with the packed mark at C_n-n+1. The implicit rows do
not yet give an implicit solver.

## 1. Comparing slots

A depth word v is a set of bits (a,j) for 1<=a<=v_j,
in priority order of increasing a and then decreasing j.
Include all ranks j=1,...,n-1 at every height when comparing,
padding impossible bits with zero. Its path in the tree is
this sorted list of set bits.

The following key orders **all slots**, even at different vertices.
Use the indicator vector in priority order, zero before one.
For h=max v and p its first occurrence, add just one extra set
bit, a marker immediately after

    (h,i) if i<=p,    (h+1,i) otherwise

for slot (v,i). Each potential marker has a separate place
between consecutive ordinary bits. At O_n the second case
always applies. All actual set bits of v precede the marker.

To prove this, at a vertex p the available child edges are in
**decreasing** priority order in the local contour list. Ranks
above p can add bits at height h+1 and then ranks below p can
add bits at h. Within each group ranks occur in increasing order.
The marker positions give exactly the same order, with a slot
before the entire subtree for a child at that slot. At the root
there is just one group. Thus for two paths diverging at a
vertex, including a path ending with a marker there, the later
next bit in priority order occurs earlier on the contour.
This is exactly lexicographic comparison.

## 2. Deleting the moving rank

For any depth word u of width m=n-1, write a=u_(i-1). Insert
either a or a+1 at i, shifting the old indices j>=i up one.
The results are the lower and higher endpoints of a legal
edge. Conversely every edge of gate i arises once this way.
With shifted indices put g=(a+1,i). A nontree edge is exactly
one for which some original set bit is later than g. The
higher word would otherwise have its first maximum at i.
In particular, for a nontree edge the first difference between
the endpoint keys is g itself, proving the orientation claim.

Read the u's at slot i of their width-m tree contour. If i=m
use a virtual slot m immediately after m-1 before returning to
slot 1, so at O_m it comes last. Equivalently take the marked
order with O_m moved to the end. At m=1 there is one word.
In the shifted bit coordinates the marker for this order is at
the missing rank i, just after the first priority of rank i
following the last set bit. This follows directly by placing
the marker before the child of old rank i in the local contour
list. The virtual case places it between ranks m-1 and 1.

**Both nontree lists are in this contracted order**, deleting
the u's belonging to tree edges. To see it, first compare two
paths neither a prefix of the other. The first different actual
bit decides their order. In the lower expansion the new bits at i
duplicate the bits at i-1 immediately following them. The first
difference can move one position earlier with the same sign.
In the higher expansion the inserted bit at height one is set
and each subsequent one is determined by an earlier bit at i-1.
Thus order is preserved.

If the shorter path is a prefix of the longer and represents a
nontree edge, then a is fixed on the whole subtree. In fact
(a+1,i-1), if possible, is the bit immediately after g and is
unset, while the path already has a later bit. All the inserted
bits in either expansion are identical on the two paths and
precede the last set bit of the shorter. Its marker therefore
has exactly the contracted position, settling this case too.

The higher endpoint list even works with **all** edges. In the
remaining prefix case, the shorter path is a tree case, so
g is its first rank-i priority after its last bit. For a>0
this uses the set bit (a,i-1) immediately following (a,i).
After higher insertion g becomes its last set bit, and its own
slot is last at that vertex. If the first extra bit of the longer
path is before g the shorter comes first by ordinary comparison.
If it is after g the shorter becomes a prefix ending with g and
comes last by its marker. These are precisely the contracted
comparisons. The extension to all edges fails for the lower list
already at n=3, i=2.

## 3. Direct rank and select

The [implementation](rank_queues.py) counts at the original width
to handle arbitrary cuts. In a subtree anchored at d, the
[coordinate bounds](rank-contour.md#3-count-a-subtree-without-constructing-it)
are individual intervals with the usual rise constraint.
Fix v_(i-1)=a and v_i=a or a+1 according to the list. Require
v_(i+1)<=a+1 if that entry exists. The count factors into a head
ending at a and a continuation starting with an incoming depth a.
Subtract the same product with the head capped at a and the
continuation capped at a+1. Exactly the tree cases are removed.

For bounds [l_j,r_j], including any caps, a string count uses

    f_j(k) = [l_j<=k<=r_j] sum_(t>=k-1) f_(j-1)(t).

With suffix sums this takes O(n²) additions. Summing the products
over a takes O(n³) arithmetic per subtree. There are only O(n³)
subtrees examined along a rank or select descent and all numbers
have O(n) bits. Selecting the lower word and ranking its mate
gives both positions. Ranking an arbitrary cut counts each type
in skipped subtrees and tests individual slots on the path.

Write L(x), U(x) for the two counts strictly before slot x in
any one queue. For a chord (a,b), the interlacement row on
that queue, in zero-based pair indices, is

    + [L(a+1), L(b))  -  [U(a+1), U(b)).

The symmetric difference counts crossing chords. The strictly
contained chords have indices in [L(a+1), U(b)), empty if
reversed. Sum these counts over the ranks. The chords crossing
a particular cut x have indices [U(x),L(x)), and within a
rank every two such chords cross each other.

## 4. Upper bound on strict nesting

Take a chain of strictly nested chords. Their gate ranks are
distinct by Section 2. Their changed bits occur in strictly
increasing priority order from outside to inside. Indeed both
keys of an enclosing chord agree before its changed bit, and
every interior key must have that same prefix.

Let v be the higher vertex of the innermost chord, with gate i
and first maximum p. For **every** represented rank j the height
of its changed bit is forced to be

    b_j = v_j + [v_j<=v_(j-1)].                             (1)

For the innermost this is immediate. For an enclosing chord
changing a to a+1 at j, the earlier bits ensure v_j>=a and
v_(j-1)>=a. If v_j=a this proves (1). If v_j>=a+1 the key is
on the upper side. The next ordinary bit (a+1,j-1), when
present, must be zero since even the upper endpoint has zero
there and its marker is later. Thus v_(j-1)=a and v_j=a+1.
At j=1 the fixed left depth gives the same conclusion.

In particular p cannot occur since (v_p,p) is later than (v_i,i).
These positions i,p are two nonadjacent rises followed by no
rise, as both are downward moves in v. Between the two choose
a nonrise j immediately followed by a rise j+1, allowing j+1
to be the rightmost of i,p. Such a transition exists by starting
just after the left rise. Now b_j=b_(j+1). Both j+1 and j
cannot occur. Otherwise j+1 would enclose j by priority. Both
endpoints at j must have the bit (b_(j+1),j+1) set, just as
v does. On this upper side of the enclosing chord the immediate
next bit (b_j,j) must be zero, a contradiction at the higher
endpoint of j. If j+1=p, rank j itself is excluded by priority
since its bit is later still. In all cases a second rank besides
p is missing, proving the bound.

## 5. Sharpness

The construction in `nested(n)` lists these lower endpoints,
alternating A_k, B_k for increasing k starting with k=1.
Use x^s for s repetitions.

    A_k at gate k, n>=2k+2
      0,...,k-1, k-1,k, (k+1)^(n-2k-1), k-1,...,1

    B_k at gate n-k, n>=2k+3
      0,...,k, (k+1)^(n-2k-2), k, k,...,1

A descending tail from k-1 to 1 is empty for k=1. Each edge
is legal and nontree. In A_k the higher peak k+1 occurs to its
right. In B_k a first peak k+1 lies to its left. Compare the
two lower endpoints in a row of the following table, then the
two upper endpoints. The table gives the first differing bit
and the earlier endpoint.

| Pair | Lower | Upper |
|---|---|---|
| A_k, B_k | (k,k) in favor of A_k | (k+1,n-k-1) in favor of B_k |
| B_k, A_(k+1) | (k+1,n-k-1) in favor of B_k | (k+1,n-k) in favor of A_(k+1) |

In each case the endpoint with a zero at the displayed bit
still has an actual set bit later, so markers do not intervene.
This proves nesting with exactly n-3 edges.

Finally, label each chord by the maximum length of a nesting
chain ending with it. Equal labels cannot nest, so each label
forms a queue. The constructed chain forces at least as many
queues. This last coloring assertion is existential. The
polynomial indexing algorithm uses the n-1 rank queues.

Run `python -m unittest test_rank_queues`. Checks include the
contracted orders through width nine, the maximum nesting by
independent subsequence computations through width ten, and
rank and select at widths through 33 without constructing the
full contour.
