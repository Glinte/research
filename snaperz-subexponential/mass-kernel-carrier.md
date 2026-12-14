# Finite deletion records and transport of a pile

Write A for the ordinary sweep, I for its inverse and G for A
followed by deletion of a final one. The empty eroder stays empty
and emits zero.

**Theorem.** Every h-bit G record of any Catalan row is realized by
an erodible row of width at most h, allowing the empty row. There are
O(1.73^h) such records. Given a proposed record with m zero bits, the
[constructor](mass_kernel_carrier.py) finds a witness or proves
infeasibility in O(2.4^m poly(h+1)) bit work.

This concerns unforced deletions. An arbitrary incoming stream can
change the possible outputs of a driven queue. The growth estimate
is exponential and does not give a subexponential packed count.

## A recursion on the number of zeros

Read the proposed record **backwards**, calling this word b. A
possible residual row u after the deletions must allow the following
operations in order.

* On 1 replace u by B(u) = I(u || 1).
* On 0 require u empty or ending in zero, then replace u by I(u).

Indeed G inverts these steps with the prescribed output. The question
is whether there is *any* starting u for this test. Write L_h for
the feasible reversed records of length h. This language is closed
under taking factors since one can start the eroder at any time.

Use the [erasure reflection](reverse-erasure.md) E. In the reflected
coordinates v=E(u) a 1 appends a singleton. A 0 sweeps v, requiring
the output to end in zero or be empty. This follows from
E B(u)=E(u) || 1, E I=A E, and the final bit of A E(u) being the
final bit of u.

Split v into its original prefix and an initially empty tail z.
On 1 append the singleton to z. On 0 advance the prefix by G and
call its deletion bit a. Pass a through the tail by one
[driven queue step](lazy-deletion-counting.md), requiring output
zero. This is exact by balanced-prefix coupling. In particular
if z is empty it requires a=0.

Consequently b is feasible exactly when the m arriving bits, read in
reverse order as c, can be chosen in L_m so that the tail passes
all tests. When b is all zero use the empty row. Otherwise m<h.
This proves the recursion, including the case of no arrivals.

For the width bound, by induction choose an erodible prefix v of
width at most m realizing c in reverse order. Then the original
residual u=E(v) is erodible. Reversing b from u adds h−m cells,
all by operations preserving erodibility. This proves both the
residual bound m and the initial width bound h.

## Finite growth certificate

Construct L_0 through L_16 inductively by extending feasible words by
one bit. Reject an infeasible proper suffix, then apply the recursion.
The [verification](mass_kernel_carrier_test.py) gives successive sizes

    1 2 4 8 16 31 59 110 202 365 653 1154 2025
    3521 6084 10431 17782.

On the 17782 words of length 16 keep edges deleting the first bit and
appending one bit, with resulting word in the same list. Assign weight
a for appending 0 and b for appending 1. Let M(a,b) be the largest
row sum of the 128th power of this weighted adjacency matrix. Two
integer tests, each computed by 128 matrix-vector steps from ones,
give

    100^128 M(1,1) < 173^128,      M(173,100) < 240^128.

By blocking into groups of 128, the count of length-j words passing
the length-16 restriction is O(1.73^j). Their summed weight with
zero costing 1.73 and one costing 1 is O(2.4^j). The bounded initial
word and final incomplete group cost constant factors. In particular
the first bound applies to L_j.

To decide an individual b, enumerate the arrivals one at a time,
discarding any choice with a failed tail test or a disallowed factor
in the reversed arrivals. For a subproblem with k zeros the search
therefore visits O(1.73^k poly(h+1)) nodes, including unfinished
arrival words. Test surviving full arrivals recursively with
memoization. Apart from the original call all subproblem words
have length at most m and pass the length-16 restriction. Summing
the weighted estimate proves the asserted running time. All
individual sweeps and reflections use rows of polynomial size.

Run `python3 -m unittest mass_kernel_carrier_test` for direct
G records through nine ticks, longer witness replays, and both
integer tests.
