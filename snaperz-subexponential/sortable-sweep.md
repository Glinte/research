# The sweep is an adjacent-swap scan on stack-sortable permutations

Write 231 for three entries in order whose last entry is smallest and
whose middle entry is largest. Use just the permutations that avoid 231.
Starting with the decreasing permutation, try swapping positions
1 and 2, then 2 and 3, up to n-1 and n. **Execute a swap precisely when
the new permutation still avoids 231.** Repeating this scan has exactly
the Snaperz period p_n. A terminal one means that the maximum is last.

The same scan is Bender–Knuth billiards inside a finite convex set in
a right-angled Coxeter group. The distinction between that group and
the ordinary symmetric group is important for convexity.

## 1. The bijection and the move

Number particles from one. The [depths](depth-layers.md)
d_j=j-1-p_j, with p_j the zero-based particle positions, satisfy

    d_1 = 0,    0 <= d_(j+1) <= d_j+1.

Use these as the inversion sequence of a permutation w. In other words,
d_j counts entries before position j that are larger than w_j.
This specifies w uniquely by assigning entries from right to left,
each time taking the (d_j+1)-th largest unused value.

The one-step rise bound says exactly that w avoids 231. At an ascent
the inversion count cannot rise. At a descent a>b it rises by one
plus the number of earlier values strictly between b and a. Any such
value gives the pattern. Conversely any 231 forces an adjacent descent
crossing its first value somewhere between its second and third positions.
This proves the claim without relying on equality of cardinalities.

A linear construction matches parentheses in the Dyck word W(x).
On the j-th one push index j. On the i-th zero pop one index and
put value i there. Each still pending index when j was pushed acquires
a larger value than j does, and every already popped index has smaller
value. Thus the inversion counts are precisely the Dyck heights d_j.
The inverse pushes permutation values, popping whenever the next output
of the identity permutation is available. This is the classical
[stack-sortable class](https://mathworld.wolfram.com/Stack-SortablePermutation.html).
The decreasing and increasing permutations correspond to R_n and O_n.
The final value is n precisely when d_n=0, equivalent to a terminal one.

At an ascent with inversion counts a,b one has b<=a. Swapping would
give b,a+1, so it is allowed exactly for b=a. At a descent the counts
are a,a+1 and the swap reduces them to a,a if the next depth is at
most a+1 or absent. These are precisely the two directions of the
[rank gate](facilitated-sweep.md) H_j on positions j,j+1. Alternatively
one can test an ascent by the absence of an earlier value between its
two entries, and a descent by the absence of a later value below both.
These tests concern a promised avoider. The new pattern would have
to use both swapped entries, which are adjacent.

## 2. Two decompositions at the maximum

Use one-based values, write w(x) for the image, and let c+w denote a
uniform addition to each value. The [prime wrapper](prime-slices.md)
has permutation image (|v|+1)||w(v). Concatenating Catalan words takes
the direct sum of permutations, as is immediate from the stack.
Consequently

    x=P(v)||z   gives   w(x)=(|v|+1)||w(v)||(|v|+1+w(z)),
    x=u||P(v)   gives   w(x)=w(u)||(n)||(|u|+w(v)).

Thus the first prime's length is the **first value**, and the final
prime's starting point is the **position of the maximum**. The cut
motion used in the [gap formula](slice-clock.md) literally tracks that
one value as it moves through a scan.

Omitting only H_1 leaves the first value r fixed. The next r-1 entries
are all smaller than r and the rest all larger, since any inversion
of these two groups would make a 231 starting with r. A swap crossing
their boundary is therefore impossible. The other swaps are exactly
those of the two smaller permutations, giving

    (A H_1)(P(v)||z) = P(A(v))||A(z)                       (1)

with function composition right to left. Unlike the
[leading-one cancellation](split-return-product.md), the two factors
here are always strictly smaller than n and the clock is one.
In the full scan H_1 couples them. It exchanges just the permutations
whose first or second entry is one, moving that one to the other slot.
In particular at n>=2 it is used whenever the physical head is one
or two. The head decreases by one per sweep whenever it exceeds one,
so omitting the interaction for an entire long interval cannot be
justified by (1).

## 3. A convex lift to a right-angled Coxeter group

Take generators s_1,...,s_(n-1) satisfying only involutivity and
commutation of s_i,s_j for |i-j|>1. Use right multiplication in path
order. Lift each d to the group word obtained by the following rule.

    For a=1,...,max(d), in increasing order
        for i=n-1,...,1, in decreasing order
            append s_i if d_(i+1) >= a.

Starting at the zero depth word, each listed move is an allowed
increase. Just before the increase, d_i in the partial word is a-1
by the target rise bound, and the next depth after the changing one
is at most a. Thus evaluation by H_i reaches d. The H_i are
involutions commuting at the indicated distances, so this evaluation
is defined on group elements and the lift is injective.

If an edge increases d_(i+1) from a-1 to a, the new letter s_i in
the lifted word can be moved to the very end. Within row a no lower
neighbor s_(i-1) is present because d_i=a-1. In higher rows neither
neighbor is present, since d_(i+2)<=a whenever that position exists.
All intervening letters commute. Thus the two lifts are neighbors.
The reverse move follows by involutivity. An idle generator must leave
the lifted set, since evaluation would return the same state and
multiplication by a generator changes the group element.

The lift preserves distances. Every state path lifts edge for edge,
and every group path projects by evaluation, possibly acquiring stays.
On a shortest group path between lifts there can therefore be no stay.
Every such path stays within the lift, proving geodesic convexity.
After inverting the group elements to use the left convention, the
state scan is precisely the restriction to this convex set of the
toggles in [Barkley, Defant, Hodges, Kravitz and Lee,
*Bender–Knuth Billiards in Coxeter Groups*, §1.2](https://arxiv.org/pdf/2401.17360).
Their Theorem 1.16 addresses entry into a convex set from outside.
The desired period is internal to the set.

In the symmetric group the set of avoiders itself is not convex for
n>=3. It contains both identity and reversal, and every permutation
is on some shortest path between them (sort its ascents one at a time
to reach reversal). This distinguishes the two realizations.

Run `python -m unittest test_sortable_sweep`. The [implementation](sortable_sweep.py)
checks all permutations through n=8 against the literal forbidden triple,
all Catalan swaps, scans and decompositions through n=9, and the commuting
word identity on every edge through n=8.
