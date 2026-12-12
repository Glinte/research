# A single-cycle scan with an initial interval for every terminal suffix

Number the [depths](rank-geometry.md) from zero. At each rank
i=1,...,n-1 use the ordinary involution H_i, **except** that
a nontrivial exchange is made only when in the higher of its
two words the first maximum is at i. Call this the tree scan.

**Theorem.** The tree scan is a single cycle on all C_n states.
Starting at the all-one configuration O_n, its first C_k states
are precisely the width-k tree scan from O_k with n-k singleton
cells appended, in the same order. In particular terminal ones form
the first C_(n-1) states. The packed root has zero-based index
C_n-n+1. Ranking, unranking and arbitrary powers of this tree
scan take polynomial bit work, including all preprocessing.

Restoring the actual sweep amounts to pairing certain slots on
this one circle. Any slot and its partner can be located with the
same polynomial bound. The set of pairs can be exponentially
large. The single-cycle result applies to the tree scan only.

## 1. The spanning tree

In depths d_0=0, 0<=d_i<=d_(i-1)+1, put h=d_(i-1)+1.
H_i exchanges d_i=h and h-1 if d_(i+1)<=h, using a trailing
zero for a missing neighbor. Other values stay fixed.

At any word other than 0^n, let p be its first maximum. The
rise bound gives d_p=d_(p-1)+1 and the next depth is no higher.
Hence lowering d_p is a legal gate. Make this the parent edge.
The resulting undirected graph is a spanning tree since the
sum of depths decreases by one to 0 at the only root O_n. This
is the tree root. The physical packed root R_n instead has
depths 0,1,...,n-1.

One can read the entire path from O_n to d without comparisons
between different states. Sort the bits

    [d_i>=a],        1<=a<=i<n,

by increasing a and then **decreasing** i. Use H_i once for
each set bit, in that order. Indeed removing the last set bit
is exactly the parent rule.

## 2. A circle of slots

Put w=n-1, assuming n>=2. A slot (d,i) is the state just before
the rank gate i. The next slot applies the tree gate and advances
i cyclically. The entire slot permutation is a single cycle
of size w C_n. At O_n list slots in order 1,...,w. At any
other vertex with parent gate p list them in order

    p+1,...,w,1,...,p.

After listing a slot with an outgoing child edge, insert the
child's whole list recursively. Indeed the crossing enters the
child just after that edge. The final slot there uses the same
edge to return to the parent. Thus the list starting at (O_n,1)
is exactly one full orbit, with each slot once. Mark only slots
of index 1. They occur at every w-th position and give the
one-cycle assertion.

A nonzero word belongs to the branch at O_n with index equal to
its **last positive depth position**, by the set-bit path. The
branches occur in increasing order. Thus the marked words with
d_i=0 for i>=k are an initial interval of length C_k. Restricting
the parent rule to this subtree gives precisely the smaller
tree. At a nonroot vertex the extra slot indices are after its
parent gate and before the mark, so removing them does not
reorder any retained marks. The extra child subtrees at O_n
are after the interval. Appending zeros to depths appends
singleton cells in physical coordinates. This proves the
nested order and the terminal test.

Finally the usual expansion from R_n to O_n in n-1 steps uses
only tree edges. The initial ramp of depth increases ends at
the first maximum. Lower it, then lower each remaining occurrence
of that maximum from left to right. These are precisely the
nontrivial rank moves in the sweep on this state. The resulting
maximum is one smaller. This gives the claimed rank of R_n.

## 3. Count a subtree without constructing it

For a nonzero vertex d let h=max d and p be its first occurrence.
Descendants including d are the words having the same sorted
bit prefix up to and including (h,p). Equivalently

* left of p, keep depths below h-1 fixed, allowing entries h-1
  to become any value at least h-1,
* at p and to its right, keep depths below h fixed, allowing h
  to become any value at least h.

Impose the ordinary rise bound as well. Split these free entries
into consecutive runs. A run of length k on just one side
contributes the factor C_k. Subtract its lower bound. The first
value is then zero by the preceding fixed entry or the left
boundary. The next fixed entry imposes no further condition.
The normalized run is any depth word.

There is one joint run of s>=1 entries h-1 just before p and
t>=1 entries h beginning at p. Subtract h-1 throughout. The
last t entries must be strictly positive. Split by the location
q of the last zero, starting at index zero. There is a free
prefix of length q and a strictly positive suffix of length
s+t-1-q that becomes free after subtracting one. The joint
factor is therefore

    sum_(q=0)^(s-1) C_q C_(s+t-1-q).                       (1)

Multiply the factors. For O_n use C_n directly. This proves the
formula in [rank_contour.py](rank_contour.py).

A whole subtree contributes its size in marked points, and w
times that number in slots. Ranking descends along the set-bit
path, adding skipped slots and whole subtree sizes. Unranking
subtracts the same sizes and descends on the first containing
subtree. At most n(n-1)/2 edges are followed. At each vertex
there are at most n positions to test, and each size formula
takes O(n) operations on O(n)-bit integers given C_0,...,C_n.
This gives a simple polynomial bit bound. For tree powers add
the desired number of sweeps modulo C_n between ranking and
unranking.

## 4. Restoring each missing edge

For each edge (d,H_i d) outside the tree, pair its two slots
(d,i) and (H_i d,i). These pairs are disjoint. The **actual**
slot permutation is

    exchange paired slots, then advance one in circle order.    (2)

Indeed at both endpoints the tree gate would have stayed put.
At every unpaired slot the two rules agree. On taking w steps
from a marked slot, (2) produces the ordinary swept state, with
no retiming. In particular each pair spans a multiple of w
slots and its intervening mark count is known from the two
ranks. These statements also hold after rotating the circle to
put the packed mark first.

Run `python -m unittest test_rank_contour`. Checks include all
subtree sizes and nested marked orders through width nine, all
slots and restored sweeps through width seven, and individual
ranks at widths through 96, where the full lists are never built.
