# One increment and a cubic grammar of integer jumps

Here is a second way to put the ordinary sweep on a numbered
circle. Unlike the [first-maximum contour](rank-contour.md),
this one uses the **leftmost downward move**. It has a closed
rank formula in the original occupancy coordinates.

**Theorem.** Number the C_n states from zero as below. The
ordinary sweep is addition of one modulo C_n, followed by
n-1 layers of disjoint transpositions in order. Across all
layers there are O(n²) distinct signed jump lengths. The
complete lists giving the jump at **every index** in each layer
have a shared grammar of O(n³) concatenations and constant runs.
Every run length and every displacement has O(n) bits. The
grammar can be built with O(n³) arithmetic and dictionary
operations on such numbers.

A single jump length can occur in exponentially many separated
locations. At n=96 the [implementation](colex_sweep.py) builds
1,051,927 rules, including a dummy rule, for all 95 layers of
3,721,443,204,405,954,385,563,870,541,379,246,659,709,506,697,378,694,300
positions each. These are lists in **state order**. The resulting
exact clock still takes a lap. The [block
bound](colex-blocks.md) determines the threshold for combining
consecutive layers into a single list of integer jumps.

## 1. Cyclic colex order

Let s_j be the mass strictly before cell j, with zero-based cells,
s_0=0 and s_n=n. Choose the variables from right to left. At
s_(j+1)=t choose s_j in this order

    j, t, t-1, ..., j+1.                                    (1)

The first state is O_n, all singletons. The first C_k states
are all width-k states in their own order followed by n-k
singletons. In particular terminal ones form the initial interval
of size C_(n-1).

The number of possible prefixes of j+1 cells of mass t>=j+1 is

    B(j,t) = binom(t+j,j) - binom(t+j,j-1).

Use zero for the binomial with lower index -1. This follows
by induction from B(0,t)=1 and B(j,t)=sum_(u=j)^t B(j-1,u).
In particular B(j-1,j)=C_j. Within (1) the group s_j=s has
size B(j-1,s). The zero-based rank is consequently

    F(x) = sum_(j=1)^(n-1) [s_j>j]
                 (C_j + B(j,s_(j+1)) - B(j,s_j)).             (2)

Subtracting group sizes in reverse coordinate order unpacks the
rank, with at most O(n²) comparisons and subtractions.

## 2. Carry only through the initial singleton outputs

Define D by running the ordinary physical-coordinate gates from
the left, stopping after the first gate whose finalized output
is greater than one. If there is no such gate, finish the sweep.
Then D adds one to (2) modulo C_n.

Indeed a digit j is at the end of (1) when s_j=j+1. Carrying
through the earlier digits resets each s_h to h and leaves a
current left occupancy s_j-j+1 at gate j-1. Thus s_j=j+1
causes a push and reset to j. A digit s_j>=j+2 decrements
by one and ends the carry. A digit s_j=j pulls all the way
to s_(j+1)>=j+1 and ends the carry. These are exactly the
successor operations in (1). Complete carry gives O_n.

For a word y put b equal to the first cell of occupancy at
least two, or n if absent. After the increment, the remaining
ordinary gates sweep just y[b+1:] and fix its complement.
This is also the product of independent ordinary sweeps on
the smaller trees below that first branching vertex, by the
[forest decomposition](reset-coupling.md).

## 3. Restoring the rest by jumps

Take particle ranks starting at one. Use the
[rank gates](facilitated-sweep.md) H_i, from i=1 to n-1, now
only when particle i is strictly to the right of b. Call these
corrections N_i. Each fixes b and the earlier prefix. By the
binary scan of the suffix, with no particle crossing another,

    A_n = N_(n-1) ... N_1 D.                                (3)

Each N_i is an involution. An edge H_i would otherwise be used
at the first branching cell of its higher-depth endpoint. In
depths, this is exactly the first rise immediately followed by
a nonrise or the end. Deleting these edges from the set of
corrections is thus the leftmost version of the contour rule.
The first two corrections are identities.

For the numeric formulas, suppose particle i is at site j-1,
and write

    r=s_(j-1),    s=s_j,    t=s_(j+1).

An edge needs j<n, r<i, t>=i+1, and it toggles s between
i and i+1. This moves the one particle of rank i+1. It is
a correction exactly when the prefix of length j-1 is not
all ones. On increasing s from i to i+1 the jump in F is

| Case | Signed length |
|---|---|
| j=i | C_i + B(i,t) - B(i,i+1) |
| j<i, r=j-1 | -B(j-1,i+1) |
| j<i, r>j-1 | -B(j-1,i) |

Reverse the sign when decreasing s. These formulas follow by
differencing the terms j-1 and j of (2). In the third case use
B(j-1,i+1)-B(j-2,i+1)=B(j-1,i). A prefix of length zero
always disables the move. Thus at most O(n) different jumps,
including zero, are needed at any fixed i.

## 4. Construct the actual lists

For one rank i use a grammar variable W(k,s,t) for the jumps
on prefixes of length k and mass s>=max(i,k), with next mass
t>=s. At k=n use t=n. Its length is B(k-1,s). For s>i+1 the
variable is independent of t, since the current site cannot
supply an active edge. At k=1 output one zero.

For k>1, let r be the preceding mass chosen according to (1).

* If r>=i, append W(k-1,r,s). The controlling particle is
  earlier in the word.
* If r<i, the controlling particle is at k-1. Apply the test
  and table of Section 3 with j=k. This gives a constant run
  of length B(k-2,r), with one exception. For r=k-1 its
  first element, the all-one prefix, must have jump zero.

There are O(n²) variables at this rank. Their expansions can
also be built with O(n²) operations. In the descending part of
(1) use a shared list of the groups from s down to max(k,i+2),
extending it by prepending one group whenever s grows. Each of
these groups is independent of its next mass. The two possible
groups r=i,i+1 can be added directly. All remaining descending
groups with r<i have a common jump and combined length
B(k-1,i-1)-C_(k-1) when k<i. Handle r=k-1 separately at the
very beginning. This proves the total bound with run leaves.
Doubling and adding the binary powers of a letter gives the
alternative O(n^4) bound with only single-letter leaves.

A list can have exponentially many runs even at rank three.
For every width n-4 Catalan suffix take all prefixes of mass
four and length four. In (1) each such set is a contiguous
interval. The prefixes (1,1,1,1) and (2,0,1,1) are consecutive
in that interval with respective jumps zero and five. There
are C_(n-4) distinct such internal boundaries. Expanding the
grammar into literal intervals loses the compression.

## 5. Counting

Start at index zero. Increment modulo C_n and for each i add
the jump read by descending that layer's grammar at the **current**
index. Stop on first return to zero. This counts p_n since
O_n belongs to the packed orbit. Count the visited indices
below C_(n-1) modulo two for epsilon when n>=2. Width one
has period one and epsilon zero. The procedure does not
expand the lists or reconstruct the states.

Run `python -m unittest test_colex_sweep`. Tests check all
increments and nested terminal intervals through width nine,
each layer independently through width eight, complete clocks
through width 22 and sampled large indices through width 47.
